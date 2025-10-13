# -*- coding: utf-8 -*-
"""
Created on Sun Oct 12 08:10:20 2025

@author: Suzzy
"""

import numpy as np
import matplotlib.pyplot as plt

#==============================================================
# Inicial data
#==============================================================

v0 = 5   # m/s
g = 9.8  # m/s^2

n_steps = 2000
t = np.linspace(0, 2, n_steps)

#================================================================
# Trajectory and derivate
#================================================================

y = (v0*t)-0.5*g*t**2

v = v0 - g*t              # dy/dt


#================================================================
# Peak - Maximun value - For loop
#================================================================

max_y = -np.inf       # Negative infinity
max_idx = -1          # To store the index where the maximun occurs 

for i in range (len(y)):
    if y[i]> max_y:       # Compare the previous value with the new y-value
        max_y = y[i]      # Store the maximun between the comparison
        max_idx = i       # Store index of the maximum
        
t_max = t[max_idx]        # Find the maximun time with its index
y_max = max_y             # Maximun value of y

#===================================================================
# Peak - Maximum value - while loop
#===================================================================

k = 0
n = len(y)

while k < n -1 and y[k+1]>= y[k]:
    k+=1
    

max_idx_2 = k
t_max_2 = t[max_idx_2]
y_max_2 = y[max_idx_2]


print (f"Foor loop max at the index {max_idx}: y={y_max:.6f} m at t={t_max:.6f} s")
print (f"While loop max at index {max_idx_2}: y={y_max_2:.6f} m at t={t_max_2:.6f} s")


#=====================================================================
# Plots
#=====================================================================

plt.figure(figsize= (8,7))

plt.subplot(2,1,1)
plt.plot(t, y, linewidth=2, color="black", label=r"$y(t)=v_0 t - \frac{1}{2}gt^2$")
plt.plot(t_max, y_max, "r*", markersize=10, label="Max height")
plt.title("Trajectory y(t)")
plt.legend(loc='best', handlelength=1, numpoints=1)
#plt.xlabel("Time (s)")
plt.ylabel("Position (m)")
plt.grid(True, alpha=0.3)

plt.subplot(2,1,2)
plt.plot(t, v, linewidth=2, color="black", label=r"$v(t)-gt")
plt.axhline(0.0, color="red", linewidth=1, linestyle="--")
plt.axvline(t_max_2, color="red", linewidth=1, linestyle="--")
plt.title("Velocity (Derivative) vs Time")
plt.legend(loc='best', handlelength=1, numpoints=1)
plt.xlabel("Time t (s)")
plt.ylabel("v(t) (m/s)")
plt.grid(True, alpha=0.3)


plt.tight_layout()
plt.show()

        
        