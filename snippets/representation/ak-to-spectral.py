import numpy as np
from specfabpy import state, moments, constants
L = 8 # max spectral truncation
lm, nlm_len = state.get_lm(8)
nlm = np.zeros((nlm_len), dtype=np.complex64) # state vector (expansion coefficients)

### a2 to nlm

a2 = np.diag([0.0,0.25,0.75]) # some second-order structure tensor
nlm[:constants.L2len] = state.a2_to_nlm(a2) # l<=2 expansion coefficients
a2 = moments.a2(nlm) # nlm back to a2
print('a2 is: ', a2)

### a4 to nlm

p = np.array([0,0,1]) # unidirectional CPO
a4 = np.einsum('i,j,k,l', p,p,p,p) # = deltafunction(r-p) 
nlm[:constants.L4len] = state.a4_to_nlm(a4) # l<=4 expansion coefficients
a4 = moments.a4(nlm) # nlm back to a4 
print('a4 is: ', a4)
