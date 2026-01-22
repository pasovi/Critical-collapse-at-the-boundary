
# Method based on L. N. Trefethen,Spectral  Methods  in  MATLAB(SIAM,2000) and http://blue.math.buffalo.edu/438/trefethen_spectral/all_py_files/
import numpy as np
import math
import sys
pi = math.pi
#It builds the Chebyshev grid and a differentiation matrix in a general domain (a, b)
def chebymatrix(Ncheb,a,b):

	range_cheb = np.arange(0,Ncheb+1) #discrete Cheb points
	x = np.cos(pi*range_cheb/Ncheb) #create points x_k
	t = (a+b)/2.-((a-b)/2.)*x #mapping of the points where a=rmax and b=rmin

	#creates the c_i coefficients, where i=0,Nc -> c_i=2 and the others c_i=1
	carray = np.hstack([2, np.ones(Ncheb-1), 2])*(-1)**np.arange(0,Ncheb+1) 
	#first part creates the weights [2,1,...,1,2] 
	#second part alternates sign corresponds to (-1)^(k+1) 
	#so carray=[2,-1,1,-1,...,(-1)^N·2]

	X = np.tile(t,(Ncheb+1,1)) #this creates a matrix where each row is a copy of the vector t created before
	
	dX = X.T - X  #.T means the transpose of the matrix X, so each column is a copy of the vector t now
	#here we are computing dX_ij=t_i-t_j
	#a matrix where the diagonal is t_i-t_i=0 and off-diagonal t_i-t_j (i.e. t_1-t_0)

	#vectorized construction of the off-diagonal part D_{i,j}
	Dp = (carray[:,np.newaxis]*(1.0/carray)[np.newaxis,:])/(dX+(np.identity(Ncheb+1)))       
	#first term: turns into a column vector of (N+1,1) the c_i coefficients
	#second term: column vector of shape (1,N+1)
	#these two together are c_i/c_j
	#third term is the 1/(x_j-x_i) 
	#we have to add the +Identity bc if not i=j terms have a 1/0 -> we will not use those terms but to avoid divergences
	#Dp for i=j : c_i/c_i * 1/1=1 
	Dp = Dp - np.diag(Dp.sum(axis=1))            
	#imposing the constraint D_ii=-sum_{i!=j}D_ij
	#so now new D_ii=1-(1+sum_{i!=j}D_ij)=-sum_{i!=j}D_ij

	Dcheb = Dp #rename
	#return the differentiation matrix and the physical grid t
	
	return Dcheb, t

