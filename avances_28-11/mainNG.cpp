#include "auxiliares.hpp"
#include "cond_Inici.hpp"
#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <omp.h>
#include "/usr/include/eigen3/Eigen/Dense"

// Prototipo de tu integrador RKF45
Vector5d rkf45(Vector5d& estado, double del, double sig, double a, double& h,
               double Ei, double Lzi, double kappa, double tol, double h_max, double h_min);

// Calcula el radio ISCO (Innermost Stable Circular Orbit) para métrica de Kerr (prógrado)
double calcular_r_isco(double a) {
    double z1 = 1.0 + std::cbrt(1.0 - a * a) * (std::cbrt(1.0 + a) + std::cbrt(1.0 - a));
    double z2 = std::sqrt(3.0 * a * a + z1 * z1);
    return 3.0 + z2 - std::sqrt((3.0 - z1) * (3.0 + z1 + 2.0 * z2));
}

// Mapa de color tipo "Inferno / Blackbody" para el mapa de calor (valor normalizado 0.0 a 1.0)
void mapa_calor_rgb(double val, unsigned char& r, unsigned char& g, unsigned char& b) {
    val = std::max(0.0, std::min(1.0, val));
    // Curva no lineal para resaltar detalles tenues del anillo de fotones
    val = std::pow(val, 0.45);

    r = static_cast<unsigned char>(std::min(255.0, 255.0 * std::min(1.0, val * 2.5)));
    g = static_cast<unsigned char>(std::min(255.0, 255.0 * std::max(0.0, (val - 0.35) * 1.8)));
    b = static_cast<unsigned char>(std::min(255.0, 255.0 * std::max(0.0, (val - 0.70) * 3.3)));
}

int main() {
    // 1. Resolución de la imagen: 1600 x 1250 = 2,000,000 de partículas (rayos)
    const int ANCHO = 1600;
    const int ALTO  = 1250;
    const long long TOTAL_PARTICULAS = static_cast<long long>(ANCHO) * ALTO;

    // 2. Parámetros físicos del agujero negro de Kerr y el disco
    const double a = 0.9;
    const double r_horizonte = 1.0 + std::sqrt(1.0 - a * a);
    const double r_isco = calcular_r_isco(a);
    const double r_disco_ext = 15.0; // Radio exterior del disco de acreción

    // Posición de la cámara (observador)
    const double r_obs     = 28.0;
    const double theta_obs = 78.0 * M_PI / 180.0; // 78° (inclinación clásica para ver el arco superior e inferior)
    const double phi_obs   = 0.0;

    // Semi-apertura angular de la cámara (tan(FOV/2))
    const double fov_x = 0.45;
    const double fov_y = fov_x * (static_cast<double>(ALTO) / ANCHO);

    // Parámetros del integrador RKF45
    const double h_init = 0.05;
    const double h_max  = 1.0;
    const double h_min  = 1e-6;
    const double tol    = 1e-7;
    const int max_pasos = 6000;

    // Buffer de intensidad (mapa de calor en punto flotante)
    std::vector<double> mapa_calor(TOTAL_PARTICULAS, 0.0);

    std::cout << "Iniciando simulacion de " << TOTAL_PARTICULAS << " particulas...\n";
    double t_inicio = omp_get_wtime();

    // 3. Bucle paralelo único sobre los 2 millones de rayos
    #pragma omp parallel for schedule(dynamic, 16)
    for (int py = 0; py < ALTO; ++py) {
        double v  = 1.0 - 2.0 * (py + 0.5) / ALTO; // +1 arriba, -1 abajo
        double sy = v * fov_y;

        for (int px = 0; px < ANCHO; ++px) {
            double u  = 2.0 * (px + 0.5) / ANCHO - 1.0; // -1 izquierda, +1 derecha
            double sx = u * fov_x;

            // Mapeo correcto de pantalla plana (sx, sy) -> ángulos locales de coin::condini
            double r_plano = std::sqrt(sx * sx + sy * sy);
            double y_ang   = std::atan(r_plano);   // Ángulo radial desde el eje óptico
            double x_ang   = std::atan2(sx, -sy);  // Ángulo polar en el plano de la cámara

            Vector5d state;
            state << r_obs, theta_obs, phi_obs, 0.0, 0.0;

            double delta = aux::delta(state, a);
            double sigma = aux::sigma(state, a);

            // Pasamos (x_ang, y_ang)
            std::array<double, 6> condi = coin::condini(state, x_ang, y_ang, sigma, delta, a);
            state(3) = condi[4];
            state(4) = condi[5];

            double Ei2 = aux::calcularEi2(state, condi, a, sigma, delta);
            if (Ei2 <= 0.0) continue;

            double Ei    = std::sqrt(Ei2);
            double Lzi   = aux::calcular_Lzi(state, condi, a, Ei, sigma, delta);
            double kappa = aux::calcular_kappa(state, Lzi, a, Ei);

            double h = h_init;
            double intensidad_acumulada = 0.0;
            int cruces_disco = 0;

            for (int paso = 0; paso < max_pasos; ++paso) {
                double r_prev     = state(0);
                double theta_prev = state(1);

                delta = aux::delta(state, a);
                sigma = aux::sigma(state, a);
                state = rkf45(state, delta, sigma, a, h, Ei, Lzi, kappa, tol, h_max, h_min);

                // Reflexión en los polos (theta = 0 y theta = pi) para evitar la franja central
                bool reflejo_polar = false;
                if (state(1) < 0.0) {
                    state(1) = -state(1);
                    state(4) = -state(4);
                    state(2) += M_PI;
                    reflejo_polar = true;
                } else if (state(1) > M_PI) {
                    state(1) = 2.0 * M_PI - state(1);
                    state(4) = -state(4);
                    state(2) += M_PI;
                    reflejo_polar = true;
                }

                // 2. Reducir el paso cerca de los polos para evitar el granulado
                if (state(1) < 0.15 || state(1) > M_PI - 0.15) {
                    h = std::min(h, 0.02);
                }

                double r_curr     = state(0);
                double theta_curr = state(1);

                // 3. Evaluar cruce del disco solo si no hubo reflexión polar en este paso
                if (!reflejo_polar) {
                    double d_prev = theta_prev - M_PI_2;
                    double d_curr = theta_curr - M_PI_2;

                    if (d_prev * d_curr <= 0.0) {
                        double frac    = std::abs(d_prev) / (std::abs(d_prev) + std::abs(d_curr) + 1e-15);
                        double r_cruce = r_prev + frac * (r_curr - r_prev);

                        if (r_cruce >= r_isco && r_cruce <= r_disco_ext) {
                            double factor_borde = std::max(0.0, 1.0 - std::sqrt(r_isco / r_cruce));
                            double emisividad   = std::pow(r_isco / r_cruce, 3.0) * (0.2 + factor_borde);

                            double beta = std::sqrt(1.0 / r_cruce);
                            double factor_doppler = 1.0 + 0.6 * beta * (Lzi / (Ei * r_cruce));
                            factor_doppler = std::max(0.25, std::min(2.2, factor_doppler));

                            double peso = (cruces_disco == 0) ? 1.0 : 0.45;
                            intensidad_acumulada += peso * emisividad * std::pow(factor_doppler, 3.0);
                            cruces_disco++;

                            if (cruces_disco >= 2) break;
                        }
                    }
                }

                if (r_curr <= r_horizonte * 1.04 || r_curr > 60.0) {
                    break;
                }
            }

            mapa_calor[py * ANCHO + px] = intensidad_acumulada;
        }
    }

    double t_fin = omp_get_wtime();
    std::cout << "Simulacion completada en " << (t_fin - t_inicio) << " segundos.\n";

    // 4. Normalización y guardado de la imagen (formato PPM)
    double max_val = *std::max_element(mapa_calor.begin(), mapa_calor.end());
    if (max_val <= 0.0) max_val = 1.0;

    std::ofstream img("disco_acrecion_kerr.ppm", std::ios::binary);
    img << "P6\n" << ANCHO << " " << ALTO << "\n255\n";

    for (long long i = 0; i < TOTAL_PARTICULAS; ++i) {
        unsigned char r, g, b;
        mapa_calor_rgb(mapa_calor[i] / max_val, r, g, b);
        img.put(r);
        img.put(g);
        img.put(b);
    }
    img.close();

    std::cout << "Imagen guardada como 'disco_acrecion_kerr.ppm'.\n";
    return 0;
}

Vector5d rkf45(Vector5d& estado, double del, double sig, double a, double& h,
               double Ei, double Lzi, double kappa, double tol, double h_max, double h_min) {
    Vector5d k1 = Vector5d::Zero();
    Vector5d k2 = Vector5d::Zero();
    Vector5d k3 = Vector5d::Zero();
    Vector5d k4 = Vector5d::Zero();
    Vector5d k5 = Vector5d::Zero();
    Vector5d k6 = Vector5d::Zero();

    while (true) {
        k1 << h * aux::calcular_r_dot(estado, sig, del),
              h * aux::calcular_theta_dot(estado, sig),
              h * aux::calcular_phi_dot(estado, a, Ei, Lzi, sig, del),
              h * aux::calcular_pr_dot(estado, Lzi, Ei, a, sig, del, kappa),
              h * aux::calcular_ptheta_dot(estado, Lzi, Ei, a, sig);

        Vector5d estado2 = estado + 0.25 * k1;
        double del2 = aux::delta(estado2, a), sig2 = aux::sigma(estado2, a);
        k2 << h * aux::calcular_r_dot(estado2, sig2, del2),
              h * aux::calcular_theta_dot(estado2, sig2),
              h * aux::calcular_phi_dot(estado2, a, Ei, Lzi, sig2, del2),
              h * aux::calcular_pr_dot(estado2, Lzi, Ei, a, sig2, del2, kappa),
              h * aux::calcular_ptheta_dot(estado2, Lzi, Ei, a, sig2);

        Vector5d estado3 = estado + (3.0 / 32.0) * k1 + (9.0 / 32.0) * k2;
        double del3 = aux::delta(estado3, a), sig3 = aux::sigma(estado3, a);
        k3 << h * aux::calcular_r_dot(estado3, sig3, del3),
              h * aux::calcular_theta_dot(estado3, sig3),
              h * aux::calcular_phi_dot(estado3, a, Ei, Lzi, sig3, del3),
              h * aux::calcular_pr_dot(estado3, Lzi, Ei, a, sig3, del3, kappa),
              h * aux::calcular_ptheta_dot(estado3, Lzi, Ei, a, sig3);

        Vector5d estado4 = estado + (1932.0 / 2197.0) * k1 - (7200.0 / 2197.0) * k2 + (7296.0 / 2197.0) * k3;
        double del4 = aux::delta(estado4, a), sig4 = aux::sigma(estado4, a);
        k4 << h * aux::calcular_r_dot(estado4, sig4, del4),
              h * aux::calcular_theta_dot(estado4, sig4),
              h * aux::calcular_phi_dot(estado4, a, Ei, Lzi, sig4, del4),
              h * aux::calcular_pr_dot(estado4, Lzi, Ei, a, sig4, del4, kappa),
              h * aux::calcular_ptheta_dot(estado4, Lzi, Ei, a, sig4);

        Vector5d estado5 = estado + (439.0 / 216.0) * k1 - 8.0 * k2 + (3680.0 / 513.0) * k3 - (845.0 / 4104.0) * k4;
        double del5 = aux::delta(estado5, a), sig5 = aux::sigma(estado5, a);
        k5 << h * aux::calcular_r_dot(estado5, sig5, del5),
              h * aux::calcular_theta_dot(estado5, sig5),
              h * aux::calcular_phi_dot(estado5, a, Ei, Lzi, sig5, del5),
              h * aux::calcular_pr_dot(estado5, Lzi, Ei, a, sig5, del5, kappa),
              h * aux::calcular_ptheta_dot(estado5, Lzi, Ei, a, sig5);

        Vector5d estado6 = estado - (8.0 / 27.0) * k1 + 2.0 * k2 - (3544.0 / 2565.0) * k3 + (1859.0 / 4104.0) * k4 - (11.0 / 40.0) * k5;
        double del6 = aux::delta(estado6, a), sig6 = aux::sigma(estado6, a);
        k6 << h * aux::calcular_r_dot(estado6, sig6, del6),
              h * aux::calcular_theta_dot(estado6, sig6),
              h * aux::calcular_phi_dot(estado6, a, Ei, Lzi, sig6, del6),
              h * aux::calcular_pr_dot(estado6, Lzi, Ei, a, sig6, del6, kappa),
              h * aux::calcular_ptheta_dot(estado6, Lzi, Ei, a, sig6);

        Vector5d y4 = estado + (25.0 / 216.0) * k1 + (1408.0 / 2565.0) * k3 + (2197.0 / 4104.0) * k4 - (1.0 / 5.0) * k5;
        Vector5d y5 = estado + (16.0 / 135.0) * k1 + (6656.0 / 12825.0) * k3 + (28561.0 / 56430.0) * k4 - (9.0 / 50.0) * k5 + (2.0 / 55.0) * k6;

        double error = (y5 - y4).lpNorm<Eigen::Infinity>();

        double s;
        if (error == 0.0) {
            s = 2.0;
        } else {
            s = 0.84 * std::pow(tol / error, 0.25);
            s = std::max(0.1, std::min(s, 4.0));
        }

        if (error <= tol || std::abs(h) <= h_min) {
            h = std::max(h_min, std::min(h * s, h_max));
            return y5;
        } else {
            h = std::max(h_min, h * s);
        }
    }
}