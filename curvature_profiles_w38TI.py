
import numpy as np
import math
import matplotlib.pyplot as plt  
pi = math.pi
##############
### In this file, we set up the initial conditions.
### The initial condition corresponds to a profile that has w=38...

##zeta profile
def curvature_profile_zeta(rf,muf,rmf):
        xf = rf/rmf;
        zeta_g= muf*(np.exp(-0.794123*xf**7)*(1-(0.93626*xf**2)/(1+0.90593*xf**3)))
        return zeta_g
##derivative of zeta
def curvature_profile_zeta_der(rf,muf,rmf):
        xf = rf/rmf;
        output=muf*np.exp(-0.794123*xf**7)*xf/(rmf*(1.10384+xf**3)**2)*(-2.28159+1.03348*xf**3-6.77324*xf**5+6.34151*xf**7-12.2722*xf**8+5.74497*xf**10-5.55886*xf**11)
        return output
#second derivative of zeta
def curvature_profile_zeta_der2(rf,muf,rmf):
        xf = rf/rmf
        output=muf*np.exp(-0.794123*xf**7)/(rmf**2*(1.10384+xf**3)**3)*(-2.5185+15.9711*xf**3-44.8593*xf**5-2.06696*xf**6+70*xf**7-121.918*xf**8+88.7812*xf**10-110.449*xf**11+41.5611*xf**12+22.9799*xf**13-72.2652*xf**14+112.954*xf**15-79.5032*xf**17+102.329*xf**18-31.9355*xf**20+30.9009*xf**21)
        return output
####ratio zeta'/r
def curvature_profile_zeta_der_div_r(rf,muf,rmf):
        xf = rf/rmf
        output=muf*np.exp(-0.794123*xf**7)/(rmf**2*(1.10384+xf**3)**2)*(-2.28159+1.03348*xf**3-6.77324*xf**5+6.34151*xf**7-12.2722*xf**8+5.74497*xf**10-5.55886*xf**11)
        return output
########## initial conditions for hydrodynamical variables
def density_pert(xf,muf,rmf,w):
        zeta_profile = curvature_profile_zeta(xf,muf,rmf)
        zeta_der = curvature_profile_zeta_der(xf,muf,rmf)
        zeta_der2 = curvature_profile_zeta_der2(xf,muf,rmf)
        zeta_der_div_r = curvature_profile_zeta_der_div_r(xf,muf,rmf)
        factor_zetas = zeta_der2 + 2.*zeta_der_div_r + 0.5*zeta_der**2
        output = ((-2.*(1.+w))/(5.+(3.*w)))*np.exp(-2*zeta_profile)*factor_zetas*(rmf**2);
        return output
def velocity_pert(xf,muf,rmf,w):
        zeta_profile = curvature_profile_zeta(xf,muf,rmf)
        zeta_der = curvature_profile_zeta_der(xf,muf,rmf)
        zeta_der_div_r = curvature_profile_zeta_der_div_r(xf,muf,rmf)
        factor_zetas = 2.*zeta_der_div_r + zeta_der**2
        output = (1./(5.+(3.*w)))*np.exp(-2*zeta_profile)*factor_zetas*(rmf**2);
        return output
def B_pert(xf,muf,rmf,w):
        zeta_profile = curvature_profile_zeta(xf,muf,rmf)
        zeta_der = curvature_profile_zeta_der(xf,muf,rmf)
        zeta_der2 = curvature_profile_zeta_der2(xf,muf,rmf)
        zeta_der_div_r = curvature_profile_zeta_der_div_r(xf,muf,rmf)
        factor_zetas = 4.*w*zeta_der_div_r + (w-1)*(zeta_der**2) + 2.*(1.+w)*zeta_der2
        output = (((5.+(3.*w))**-1.)/(1.+(3.*w)))*np.exp(-2*zeta_profile)*factor_zetas*(rmf**2);
        return output
#initial condition for K we have used (see the paper)
def K_initial(RR,UU,ee,BB,MM,derGG):        
        output = ( (-1./UU)*(4.*pi*ee*RR - (MM/RR**2) + derGG/(BB) ) - 2.*UU/RR ) 
        output[-1]=0. #we will apply NBC
        return output

