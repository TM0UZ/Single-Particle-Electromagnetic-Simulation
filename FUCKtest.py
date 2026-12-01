import numpy as np
import matplotlib.pyplot as plt




time = 100


y = np.array([0, 1, 5, 3, 4, 10, 8, 6, 5, 4])
x = np.linspace(0, 10, y.size())
z = np.linspace(0, 20, y.size())
fig, ax = plt.subplots()

ax.plot(x, y)
plt.show()