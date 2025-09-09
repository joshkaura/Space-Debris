

import gravity as gr
import math
import numpy as np
import matplotlib.pyplot as plt

class Spacecraft(gr.Gravity):

      def __init__(self,V0=[0], dt=0.1, t0=0,h=0.0,m=1.0):
         gr.Gravity.__init__(self,V0, dt, t0, h)
         self.m = m # When F is non null the mass plays a role
         
      def F(self,t,v):
          """ Equation to solve: 
              v[0] is z
              v[1] is dz/dt
              v[2] is phi
              v[3] is dphi/dt
          """
          #ADD YOUR CODE HERE
          z=v[0]; phi=v[2]; vz=v[1]; vphi=v[3]
          
          x=vz
          dx=-((self.G)*(self.M_E))/((self.r_0+z)**2) \
              +(self.r_0+z)*((self.omega_0)+vphi)**2 \
                  +self.F_r/self.m
          y=vphi
          dy=(-2*((self.omega_0)+vphi)*vz)/(self.r_0+z) \
              +(self.F_theta)/(self.m*(self.r_0+z))
          return(np.array([x,dx,y,dy]))   

      def min_dist_to_target(self,Fr,Ftheta,t_thrust,tmax,dt,gdt=1):
        """ Integrate equation and determine min distance to target
          : param Fr     : radial thrust (perpendicular to orbit)
          : param Ftheta : horizontal thrust (parralet to orbit)
          : param t_thrust : duration of thrust
          : param tmax : duration of integration
          : param dt : integration time step
        """
        # ADD YOUR CODE HERE (store Fr,Ftheta, t_trust in class variables ...)
        self.Fr = Fr
        self.Ftheta = Ftheta
        self.t_thrust = t_thrust
        
        z0 = -1000
        v_z0 = 0
        phi0 = -2000/self.r_0
        v_phi0 = math.sqrt(((self.G)*(self.M_E))/((self.r_0+z0)**3)) - self.omega_0
        
        self.reset([z0,v_z0,phi0,v_phi0],dt) #contains initial values
        self.iterate(tmax) #iterate until tmax reached
        
        return(self.min_min()) #returns [t_min, d_min] regarding path of spacecraft and debris
        
        
    