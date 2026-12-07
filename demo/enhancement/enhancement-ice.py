import numpy as np
from specfabpy import constants, state, viscoplastic

L = 8
lm, nlm_len = state.get_lm(L) 

"""
Synthetic unidirectional CPO (all c-axes aligned in z-direction)
"""

m = np.array([0,0,1]) 
nlm = state.nlm_ideal(m, 0, L)

"""
Anisotropic enhancement factors
"""

### Enhancement factor basis
ei, lami = state.nlm_to_eig(nlm) # use a^(2) basis (m1,m2,m3; i.e. eigenenhancements)
#ei = np.eye(3) # use Cartesian basis (x,y,z)

### Transversely isotropic monocrystal parameters for ice (Rathmann & Lilien, 2021)
n_grain  = 1        # power-law exponent: n_grain=1 => linear grain rheology, nonlinear (n_grain>1) is unsupported.
Ei_grain = (1, 1e3) # grain eigenenhancements for compression along c-axis (Ecc) and for shear parallel to basal plane (Eca)
alpha    = 0.0125   # Taylor--Sachs weight

### Calculate enhancement factors in ei frame
Ei = viscoplastic.Ei_tiso(nlm, *ei, Ei_grain,alpha,n_grain) # Ei=(E11,E22,E33,E23,E13,E12)
print(Ei)

"""
Isotropic enhancement (CAFFE method)
"""

tau = viscoplastic.synthstress(m,m) # uniaxial compression along m
Emin = 0.01 # hard to compress a single maximum
Emax = 10   # easy to shear a single maximum
n_grain = 1 # grain power-law exponent (=1 in canonical CAFFE method)
E = viscoplastic.E_CAFFE(nlm, tau, Emin, Emax, n_grain)
print(E)
