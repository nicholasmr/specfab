# N. M. Rathmann <rathmann@nbi.ku.dk>, 2023-

import numpy as np
from progress.bar import Bar

from . import constants as sfconst, state, kinematics, dynamics

def lagrangianparcel(DK, strain_target, L, Nt=100, dt=None, nlm0=None, verbose=True, \
                    iota=None, Lambda0=None, Gamma0=None, GammaGF0=None, # fabric process params \
                    nu_mul=1, orireg_nu0=None, orireg_expo0=None, # regularization \
    ):

    """
    Lagrangian parcel integrator subject to a time-constant deformation kinematics (constant ugrad)
    """
    
    ### Deformation kinematics
    
    if not ('tau' in DK): 
        #print('lagrangianparcel(): tau not set -> defaulting to tau=1')
        DK['tau'] = 1 # set T if not characteristic time-scale provided
    
    if DK['type'] == 'simpleshear' or DK['type'] == 'ss':
        # strain_target is shear angle (rad)
        if dt is None: dt = kinematics.simpleshear_gamma_to_t(strain_target, DK['tau'])/Nt
        F     = np.array([kinematics.simpleshear_F(DK['plane'], DK['tau'], dt*nt) for nt in np.arange(Nt+1)])
        ugrad = kinematics.simpleshear_ugrad(DK['plane'], DK['tau'])
        
    elif DK['type'] == 'pureshear' or DK['type'] == 'ps':
        # strain_target is axial strain
        if dt is None: dt = kinematics.pureshear_strainii_to_t(strain_target, DK['tau'])/Nt
        F     = np.array([kinematics.pureshear_F(DK['axis'], DK['q'], DK['tau'], dt*nt) for nt in np.arange(Nt+1)])
        ugrad = kinematics.pureshear_ugrad(DK['axis'], DK['q'], DK['tau'])
        
    elif DK['type'] == 'rigidrotation' or DK['type'] == 'rr':
        # strain_target is rotation angle
        raise Exception('type="rigidrotation" not yet supported')
        
    else:
        raise ValueError('Mode of deformation type="%s" not supported'%(DK['type']))
    
    D, W = kinematics.ugrad_to_D_and_W(ugrad) 
    S = D.copy() # assume coaxial stress strain-rate
    time = dt*np.arange(Nt+1)    

    ### State vector

    lm, nlm_len = state.get_lm(int(L))
    nlm  = np.zeros((Nt+1,nlm_len), dtype=np.complex64)
    if nlm0 is None: nlm[0,:] = state.nlm_iso(L) # initially isotropic distribution
    else:            nlm[0,:] = nlm0 # initial state provided by caller
    nlm_dummy = nlm[0,:].copy()
    
    ### Steady CPO operators

    M_zero = np.zeros((nlm_len,nlm_len), dtype=np.complex64)

    # Regularization
    if orireg_nu0 is None: M_REG = nu_mul * dynamics.M_REG(nlm_dummy, D) # use (scaled) version of per-L optimized regularization
    else:                  M_REG = dynamics.M_REG0(nlm_dummy, D, orireg_nu0, orireg_expo0) # use custom regularization with user defined "nu" and "expo"
    
    # CDRX
    M_CDRX = dynamics.M_CDRX(nlm_dummy) if (Lambda0 is not None) else M_zero

    # Lattice rotation
    M_LROT = dynamics.M_LROT(nlm_dummy, D, W, iota) if (iota is not None) else M_zero
           
    # DDRX, grad flow (linear) version
    M_DDRX_GF = dynamics.M_DDRX_GF(nlm_dummy, S) if (GammaGF0 is not None) else M_zero
    
    ### Process rate factors 
    
    Gamma0_   =   Gamma0(ugrad=ugrad) if callable(Gamma0)   else Gamma0
    GammaGF0_ = GammaGF0(ugrad=ugrad) if callable(GammaGF0) else GammaGF0 # EXPERIMENTAL
    Lambda0_  =  Lambda0(ugrad=ugrad) if callable(Lambda0)  else Lambda0
    
    ### Euler integration

    if verbose: bar = Bar('DK=%s :: L=%i :: Nt=%i :: dt=%.1e ::'%(DK['type'],L,Nt,dt), max=Nt-1, fill='#', suffix='%(percent).1f%% - %(eta)ds')
    
    for nt in np.arange(1,Nt+1):
        nlm_prev = nlm[nt-1,:]
        M = M_LROT + M_REG
        M += Lambda0_*M_CDRX if (Lambda0_ is not None) else M_zero
        M += GammaGF0_*M_DDRX_GF if (GammaGF0_ is not None) else M_zero
        M += Gamma0_*dynamics.M_DDRX(nlm_prev, S) if (Gamma0_ is not None) else M_zero
        nlm[nt,:] = nlm_prev + dt*np.matmul(M, nlm_prev)
        
        if verbose: bar.next()
    if verbose: bar.finish()
            
    return nlm, F, time, ugrad
    
#-------------------------
# DISCRETE SOLVERS
#-------------------------

class DFSE():
    
    """
    Discrete Finite Strain Ellipse (FSE) solver
    
    Based on Lev and Hager (2008) 
    """

    def __init__(self, dim=2, F0=None):
        self.dim = dim
        self.F = F0 if F0 is not None else np.eye(dim)

    def evolve(self, L, dt):
        F0 = self.F.copy()
        A = np.eye(self.dim) - dt/2*L
        B = np.eye(self.dim) + dt/2*L
        self.F = np.matmul(np.linalg.inv(A), np.matmul(B, F0))
        
    def eigenframe(self):
        return state.eig2(F2C(self.F)) # first entry is largest stretching ratio pair  
   
def F2C(F):

    """
    Deformation gradient to C
    """
    
    Finv = np.linalg.inv(F)
    C = np.dot(Finv.T, Finv)
    #C = np.dot(F.T, F) # wrong principal directions?
    return C
    
class DDM():

    """
    Discrete Directors Method (DDM) for initially isotropic vector bundle of crystallographic axes
    
    Note: Also implemented as a much faster version in Fortran module, ri_LROT() (dynamics.f90)
    """

    def __init__(self, iota=+1, N=1000, v0=None):
    
        self.iota = iota
        self.N = N
        self.v = np.zeros((N,3))        

        # Initialize with randomly distributed vector bundle
        if v0 is None:
            for ii in np.arange(N):
                phi = np.random.uniform(0, 2*np.pi)
                theta = np.arccos(1-2*np.random.uniform(0, 1))
                x = np.sin(theta) * np.cos(phi)
                y = np.sin(theta) * np.sin(phi)
                z = np.cos(theta)
                self.v[ii,:] = [x,y,z]
                
        # If more than 3 vectors, set the passed list of init vectors
        elif len(v0.flatten()) > 3:
            self.N = v0.shape[0]
            self.v = v0 # (num, xyz)
            
        else:
            for ii in np.arange(self.N): self.v[ii,:] = v0

    @staticmethod 
    def velocityfield(v0, L, iota=1):
        D = (L + L.T)/2 # L is velocity gradient
        W = (L - L.T)/2
        v0sq = np.einsum('ni,nj->nij', v0,v0) 
        dvdt = np.einsum('ij,nj->ni', W, v0) # W.v
        asymprod = np.einsum('nij,jk->nik', v0sq, D) - np.einsum('ij,njk->nik', D, v0sq)
        dvdt += iota*np.einsum('nij,nj->ni', asymprod, v0) # iota*(v^2.D - D.v^2).v
        return dvdt

    def evolve(self, L, dt):
        self.v += dt*self.velocityfield(self.v, L, iota=self.iota)
        # re-normalize
        norms = np.linalg.norm(self.v, axis=1)
        self.v = np.array([self.v[ii,:]/norms[ii] for ii in np.arange(self.N)])

    def a2(self):
        return np.mean(np.einsum('ni,nj->nij', self.v, self.v), axis=0)

    def eigenframe(self, modelplane=None):
        return state.a2_to_eig(self.a2(), modelplane)

