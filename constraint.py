import numpy as np
from numpy import pi

def hamiltonian_constraint_initial(DD, RR, ee, MM, BB):
    # Pointwise H_{k,l}
    return (1./BB) * (DD.dot(MM) - 4.*pi*ee*(DD.dot(RR))*RR**2)


def H_L2_cheb(H, N_cheb):
    """
    Computes the L2 norm shown in the paper:
        ||H||_2 = sum_l [ 1/N_cheb[l] * sqrt( sum_k |H_{k,l}|^2 ) ]

    H: array of shape (N_k, N_l)
    N_cheb: array length N_l
    """
    # inner sum over k
    inner = np.sqrt(np.sum(H**2, axis=0))     # shape (N_l,)
    # outer sum over l
    return np.sum(inner / N_cheb)


def H_radial_profile(H, N_cheb):
    """
    Returns H_rad[l] = (1/N_cheb[l]) * sqrt(sum_k H_{k,l}^2)
    """
    inner = np.sqrt(np.sum(H**2, axis=0))  # sum over k
    return inner / N_cheb
