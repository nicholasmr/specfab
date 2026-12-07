import numpy as np
from specfabpy import state, dynamics

# L=8 truncation is sufficient in this case, but larger L allows a very strong fabric to  
#  develop and minimizes the effect that regularization has on low wavenumber modes (l=2,4)
L = 8
lm, nlm_len = state.get_lm(L)

### Stress tensor experienced by parcel

S = np.diag([0.5, 0.5, -1.0]) # uniaxial compression along z-axis

### Numerics

Nt = 25   # number of time steps
dt = 0.05 # time step size

### Initial state

nlm = np.zeros((Nt,nlm_len), dtype=np.complex64) # state vector
nlm[0,:] = state.nlm_iso(L) # normalized isotropic state at t=0

### Euler integration

for tt in np.arange(1,Nt):

    nlm_prev = nlm[tt-1,:] # previous solution
    Gamma0 = 10            # DDRX rate factor magnitude
    M = Gamma0 * dynamics.M_DDRX(nlm_prev, S) # DDRX operator
    nlm[tt,:] = nlm_prev + dt*np.matmul(M, nlm_prev) # Euler step
