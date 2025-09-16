
import math
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit
data = np.genfromtxt("data/AthmDensity.csv", delimiter=",", skip_header=1)

#for the x axis, h values

npdata=np.array(data)
data2=npdata.flatten('F') #converts to 1D array, first half h vals, second half p vals
length=(int(len(data2)/2))
h_vals=data2[0:length]
p_vals=data2[length:]
log_p_vals=[]
for i in range(len(p_vals)):
    logpval=math.log(p_vals[i])
    log_p_vals.append(logpval) #creates new array of log of original p values
    i+=1

def eqn(h,a,l,s): #p eqn function
    B=8.82*(10**7)
    h_0=1
    p=a*np.exp(-h*l) + B*((h/h_0)**(-s)) #equation for p
    return p

parameters, covariance = curve_fit(eqn, h_vals, p_vals) #
a=parameters[0]
l=parameters[1]/100000000 #need to divide by 1000^3 for km conversion
s=parameters[2]

print('a =',a)
print('l =',l)
print('s =',s)

plt.xlabel('h (km)')
plt.ylabel('dens (kg/m^3)')

plt.plot(h_vals,log_p_vals,'*',color='blue') 
plt.plot(h_vals,log_p_vals,color='red')

plt.waitforbuttonpress()