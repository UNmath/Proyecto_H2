import matplotlib.pyplot as plt
from PIL import Image

img = Image.open("disco_acrecion_kerr.ppm")
img.save("disco_acrecion_kerr.png")  # Guarda copia en PNG

plt.figure(figsize=(12, 9))
plt.imshow(img)
plt.axis("off")
plt.tight_layout()
plt.show()