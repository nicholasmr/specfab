import numpy as np
from specfabpy import constants, moments, state, reducedrep

L = 6 # spectral truncation
lm, nlm_len = state.get_lm(L)

"""
Construct an arbitrary CPO state
"""
a2 = np.diag([0.1,0.2,0.7]) # some second-order structure tensor
nlm = np.zeros((nlm_len), dtype=np.complex64) # full form of state vector
nlm[:constants.L2len] = state.a2_to_nlm(a2) # l<=2 expansion coefficients from a2
print('original:', nlm)

"""
Get reduced form of state vector, rnlm
"""
rnlm_len = reducedrep.rnlm_lenvec[L]
rnlm = np.zeros((rnlm_len), dtype=np.complex64) # reduced state vector
rnlm[:] = reducedrep.nlm_to_rnlm(nlm, rnlm_len) # reduced form
print('reduced:', rnlm)

"""
Recover full form (nlm) from reduced form (rnlm)
"""
nlm[:] = reducedrep.rnlm_to_nlm(rnlm, nlm_len)
print('recovered:', nlm)
