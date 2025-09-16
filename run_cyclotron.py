from cyclotron import *
import numpy as np
import matplotlib.pyplot as plt
import sys

x_off = -0.02        # to better center the spiral
x0= -__XXX__ + x_off  # initial x position
y0=0.0               # initial y position
vx0=0.0              # initial speed along the x axis
vy0= __VVV__         # initial speed along the y axis
dt = 1e-11           # time step in second. Much smaller than the frequency
t0 = 0
tmax = 5e-7
B = 1
dV = 0 #2e6 # 2MV

ode = CyclotronRK4([x0, y0, vx0, vy0], dt, t0, B, dV) 

ode.iterate(tmax)

plt.xlabel("x", fontsize=22) # Set horizontal label 
plt.ylabel("y", fontsize=22) # Set vertical label   
ode.plot(2, 1, "b-") # plot y(x) in blue
ode.draw_Ds()        # Draw the 2 Ds on toip of the trajectory
plt.axes().set_aspect('equal') # ensure same unit along x and y
plt.savefig("cyclotron.pdf")
plt.show()

