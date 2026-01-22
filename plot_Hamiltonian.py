import numpy as np
import matplotlib.pyplot as plt

# Load data from both files
data1 = np.loadtxt('hamiltonian.dat', skiprows=1)

# Unpack the columns
t1, H2 = data1[:, 0], data1[:, 1]
import matplotlib.pyplot as plt

plt.figure(figsize=(7, 5))

plt.loglog(t1, H2, lw=2)

plt.xlabel(r"$t/t_H$", fontsize=14)
plt.ylabel(r"$||\mathcal{H}||^2$", fontsize=14)

plt.xlim(5e-3, 5e1)
plt.ylim(1e-7, 1e-1)

# --- ticks on all sides ---
plt.tick_params(
    which='both',
    direction='in',
    top=True,
    right=True,
    length=6,
    width=1.2
)

# --- minor ticks ---
plt.minorticks_on()
plt.tick_params(which='minor', length=3)

# --- thicker frame ---
ax = plt.gca()
for spine in ax.spines.values():
    spine.set_linewidth(1.2)

# optional: very light grid or none
plt.grid(False)
plt.grid(True, which='major', alpha=0.3)

plt.tight_layout()
plt.show()
