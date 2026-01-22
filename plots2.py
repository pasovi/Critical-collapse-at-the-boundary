import numpy as np
import matplotlib.pyplot as plt

# Load data from both files
data1 = np.loadtxt('compact.dat', skiprows=1)

# Unpack the columns
t1, Cmax0_1, Cmax_1 = data1[:, 0], data1[:, 1], data1[:, 2]

# --- Plot 1: Cmax0(t)  ---
#plt.figure(figsize=(8, 5))
#plt.plot(t1, Cmax0_1)
#plt.xlabel('Time (t)')
#plt.ylabel('Cmax0')
#plt.title('Cmax0(t)')
#plt.grid(True)
#plt.tight_layout()
#plt.show()


# --- Plot 2: Cmax0(t) close ---
plt.figure(figsize=(8, 5))
plt.plot(t1, Cmax0_1)
plt.xlabel('Time (t)')
plt.ylabel('Cmax0')
plt.xlim(170,13200)
plt.ylim(0,2)
plt.title('Cmax0(t) close')
plt.grid(True)
plt.tight_layout()
plt.show()


# --- Plot 3: Cmax(t)  ---
plt.figure(figsize=(8, 5))
plt.plot(t1, Cmax_1)
plt.xlabel('Time (t)')
plt.ylabel('Cmax')
plt.xlim(170,1395.8)
plt.title('Cmax(t)')
plt.grid(True)
plt.tight_layout()
plt.show()

