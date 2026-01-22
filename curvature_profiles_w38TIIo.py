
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
        zeta_g= muf*(np.exp(-1.0939*xf**(4.685))*(1+(1.03906*xf**2)/(1+1.05915*xf**3)))
        return zeta_g
##derivative of zeta
def curvature_profile_zeta_der(rf,muf,rmf):
        xf = rf/rmf;
        output=muf*np.exp(-1.0939*xf**(4.685))/(rmf*(0.944149+xf**3)**2)*(1.85247*xf-4.56845*xf**3.685-0.981025*xf**4-4.74688*xf**5.685-9.67739*xf**6.685-5.02768*xf**8.685-5.12493*xf**9.685) 
        return output
#second derivative of zeta
def curvature_profile_zeta_der2(rf,muf,rmf):
        xf = rf/rmf
        output=muf*np.exp(-1.0939*xf**(4.685))/(rmf**2*(0.944149+xf**3)**3)*(1.74901-15.8945*xf**2.685-12.9673*xf**3-34.4424*xf**4.685-50.5042*xf**5.685+1.96205*xf**6+22.1054*xf**7.37-44.4783*xf**7.685-53.4918*xf**8.685+22.9687*xf**9.37+70.2389*xf**10.37-8.47165*xf**10.685-18.8854*xf**11.685+48.6549*xf**12.37+74.3939*xf**13.37+25.7665*xf**15.37+26.2649*xf**16.37)
        return output
####ratio zeta'/r
def curvature_profile_zeta_der_div_r(rf,muf,rmf):
        xf = rf/rmf
        output=muf*np.exp(-1.0939*xf**(4.685))/(rmf**2*(0.944149+xf**3)**2)*(1.85247-4.56845*xf**2.685-0.981025*xf**3-4.74688*xf**4.685-9.67739*xf**5.685-5.02768*xf**7.685-5.12493*xf**8.685) 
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

