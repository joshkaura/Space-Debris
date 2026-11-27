
import math

import numpy as np

from .ode_rk4 import ODE_RK4


class Gravity(ODE_RK4):
  def __init__(self,V0=[0], dt=0.1, t0=0,h=0.0):
      """ V0 : initial conditions for z, v_z, phi, v_phi.
          dt : integration time step
          t0 : initial time
          h : altitude of the target orbit
      """
      super().__init__(V0,dt,t0)
      self.h = h
      self.G = 6.673e-11
      self.M_E = 5.97e24
      self.R_E = 6370e3
      self.r_0 = self.R_E+h
      self.omega_0 = math.sqrt(self.G*self.M_E/self.r_0**3)
      self.F_r = 0
      self.F_theta = 0
      self.m = 1
      self.t_last = 0
      self.d_last = -1
      self.d_butlast = -1
      self.d_min = []
      self.d_max = []

  def reset(self, V0, dt, t0=0):
      """ Reset the integration parameters; see __init__ for more info."""
      super().reset(V0, dt, t0)
      self.t_last = 0
      self.d_last = -1
      self.d_butlast = -1
      self.d_min = []
      self.d_max = []

      
  def F(self,t,v):
      """ Equation to solve: 
          v[0] is z
          v[1] is dz/dt
          v[2] is phi
          v[3] is dphi/dt
      """
      z=v[0]; vz=v[1]; vphi=v[3]
      
      x=vz
      dx=-((self.G)*(self.M_E))/((self.r_0+z)**2) \
          +(self.r_0+z)*((self.omega_0)+vphi)**2 \
              +self.F_r/self.m
      y=vphi
      dy=(-2*((self.omega_0)+vphi)*vz)/(self.r_0+z) \
          +(self.F_theta)/(self.m*(self.r_0+z))
      return(np.array([x,dx,y,dy]))   
 
  def dist_2_reference(self):
      z=self.V[0]; phi=self.V[2]
      #spacecraft radius = self.r_0 + z, 
      #assigned each index of self.V to variable name for ease of use and consistency with essay
      #distance via cosine rule, as in q4 of essay
      return(math.sqrt(self.r_0**2+(self.r_0+z)**2 \
             -2*self.r_0*(self.r_0+z)*math.cos(phi)))
  
  def post_integration_step(self):

      self.d_curr=self.dist_2_reference()
      if self.d_curr > self.d_last and self.d_last < self.d_butlast: #min point if both satisfied
          self.d_min.append([self.t_last,self.d_last]) #record min point by appending to d_min
      self.d_butlast = self.d_last
      self.d_last = self.d_curr
      self.t_last=self.t
      #equvalent to shifting values up by 1 index to perform next iteration
    
      pass
      
  def min_min(self,t_after=0):
      d_min = np.array(self.d_min)
      d_min = d_min[d_min[:,0] >= t_after]
      i = np.argmin(d_min[:,1])
      return(d_min[i,0], d_min[i,1])


