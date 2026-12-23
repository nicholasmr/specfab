# N. M. Rathmann <rathmann@nbi.ku.dk>, 2023-

import numpy as np
from . import constants as sfconst, state, kinematics, dynamics, utils

def lagrangianparcel(DK, strain_target, L, Nt=100, dt=None, nlm0=None, verbose=True, \
                    iota=None, Lambda0=None, Gamma0=None, GammaGF0=None, # fabric process params \
                    nu_mul=1, orireg_nu0=None, orireg_expo0=None, # regularization \
                    target_type='legacy', # meaning of strain_target \
                    **kwargs # ignored (previously passed to solve_ivp)
    ):

    """
    CPO evolution of a Lagrangian parcel subject to a time-constant deformation kinematics (constant ugrad) and coaxial stress, using the exact solution of the fabric model (see dynamics.f90)

    target_type : meaning of strain_target
        'legacy'    : shear angle (rad) if simple shear, axial strain if pure shear
        'time'      : time, in units of DK['tau']
        'effstrain' : effective strain, i.e. time multiplied by utils.effstrainrate(ugrad)

    Nt   : number of equal steps to the target; the Nt+1 solutions returned include the initial state
    dt   : time step size. If set, strain_target is not used
    nlm0 : initial state (nlm_len), or many initial states (state, nlm_len). Default is isotropic
    iota, Lambda0, Gamma0, GammaGF0 : process disabled if None. Rate factors are per unit time, whatever the target_type, and may be functions of ugrad

    Returns nlm, F, time, ugrad where nlm is (Nt+1, nlm_len), or (state, Nt+1, nlm_len) if there are many initial states
    """
    
    if kwargs and verbose: print('lagrangianparcel(): ignoring unused arguments: %s'%(', '.join(kwargs)))
    
    ### Deformation kinematics
    
    if not ('tau' in DK): 
        #print('lagrangianparcel(): tau not set -> defaulting to tau=1')
        DK['tau'] = 1 # set T if not characteristic time-scale provided
    
    if DK['type'] == 'simpleshear' or DK['type'] == 'ss':
        strain_to_t = lambda strain: kinematics.simpleshear_gamma_to_t(strain, DK['tau']) # shear angle (rad)
        t_to_F      = lambda t: kinematics.simpleshear_F(DK['plane'], DK['tau'], t)
        ugrad       = kinematics.simpleshear_ugrad(DK['plane'], DK['tau'])
        
    elif DK['type'] == 'pureshear' or DK['type'] == 'ps':
        strain_to_t = lambda strain: kinematics.pureshear_strainii_to_t(strain, DK['tau']) # axial strain
        t_to_F      = lambda t: kinematics.pureshear_F(DK['axis'], DK['q'], DK['tau'], t)
        ugrad       = kinematics.pureshear_ugrad(DK['axis'], DK['q'], DK['tau'])
        
    else:
        raise ValueError('Mode of deformation type="%s" not supported'%(DK['type']))
    
    D, W = kinematics.ugrad_to_D_and_W(ugrad) 
    S = D.copy() # assume coaxial stress strain-rate
    
    ### Time steps
    
    if target_type not in ('legacy','time','effstrain'): raise ValueError('target_type="%s" not supported'%(target_type))
    if dt is None:
        if target_type == 'legacy':    dt = strain_to_t(strain_target)/Nt
        if target_type == 'time':      dt = strain_target/Nt
        if target_type == 'effstrain': dt = strain_target/utils.effstrainrate(ugrad)/Nt
        
    time = dt*np.arange(Nt+1)
    F = np.array([t_to_F(t) for t in time])

    ### Initial state(s)

    if nlm0 is None: nlm0 = state.nlm_iso(L) # initially isotropic distribution
    many = np.ndim(nlm0) == 2 # many initial states?
    nlm0 = np.array(nlm0, ndmin=2) # (state, nlm_len)
    
    ### Process rate factors 
    
    rate = lambda r: 0 if r is None else (r(ugrad=ugrad) if callable(r) else r)
    Gamma0_, GammaGF0_, Lambda0_ = rate(Gamma0), rate(GammaGF0), rate(Lambda0)
    
    ### Linear operator (steady)
    
    if iota is None: iota, W = 0, 0*W # no lattice rotation
    M_linsum = lambda nu: dynamics.M_linsum(nlm0[0], D,W,S, iota,Gamma0_,GammaGF0_,Lambda0_, nu)
    if orireg_nu0 is None: M = M_linsum(nu_mul) # use (scaled) version of per-L optimized regularization
    else:                  M = M_linsum(0) + dynamics.M_REG0(nlm0[0], D, orireg_nu0, orireg_expo0) # use custom regularization with user defined "nu" and "expo"

    ### Exact solution

    if verbose: print('DK=%s :: L=%i :: Nt=%i :: dt=%.1e'%(DK['type'],L,Nt,dt))
    nlm = dynamics.nlm_expm(nlm0, time, M) # CPO state(s) along trajectory (state, time, nlm_len)
    nlm *= nlm0[:,0,None,None]/sfconst.snorm # preserve normalization of initial state(s)
    return (nlm if many else nlm[0]), F, time, ugrad
    

### OLD VERSION ###

#def lagrangianparcel(DK, strain_target, L, Nt=100, dt=None, nlm0=None, verbose=True, \
#                    iota=None, Lambda0=None, Gamma0=None, GammaGF0=None, # fabric process params \
#                    nu_mul=1, orireg_nu0=None, orireg_expo0=None, # regularization \
#                    **kwargs # for solve_ivp(**kwargs)
#    ):

#    """
#    Lagrangian parcel integrator subject to a time-constant deformation kinematics (constant ugrad)
#    """
#    
#    ### Deformation kinematics
#    
#    if not ('tau' in DK): 
#        #print('lagrangianparcel(): tau not set -> defaulting to tau=1')
#        DK['tau'] = 1 # set T if not characteristic time-scale provided
#    
#    if DK['type'] == 'simpleshear' or DK['type'] == 'ss':
#        # strain_target is shear angle (rad)
#        if dt is None: dt = kinematics.simpleshear_gamma_to_t(strain_target, DK['tau'])/Nt
#        F     = np.array([kinematics.simpleshear_F(DK['plane'], DK['tau'], dt*nt) for nt in np.arange(Nt+1)])
#        ugrad = kinematics.simpleshear_ugrad(DK['plane'], DK['tau'])
#        
#    elif DK['type'] == 'pureshear' or DK['type'] == 'ps':
#        # strain_target is axial strain
#        if dt is None: dt = kinematics.pureshear_strainii_to_t(strain_target, DK['tau'])/Nt
#        F     = np.array([kinematics.pureshear_F(DK['axis'], DK['q'], DK['tau'], dt*nt) for nt in np.arange(Nt+1)])
#        ugrad = kinematics.pureshear_ugrad(DK['axis'], DK['q'], DK['tau'])
#        
#    else:
#        raise ValueError('Mode of deformation type="%s" not supported'%(DK['type']))
#    
#    D, W = kinematics.ugrad_to_D_and_W(ugrad) 
#    S = D.copy() # assume coaxial stress strain-rate
#    time = dt*np.arange(Nt+1)    

#    ### State vector

#    lm, nlm_len = state.get_lm(int(L))
#    if nlm0 is None: nlm0 = state.nlm_iso(L) # initially isotropic distribution
#    nlm_dummy = nlm0.copy()
#    
#    ### Steady CPO operators

#    M_zero = np.zeros((nlm_len,nlm_len), dtype=np.complex128)

#    # Regularization
#    if orireg_nu0 is None: M_REG = nu_mul * dynamics.M_REG(nlm_dummy, D) # use (scaled) version of per-L optimized regularization
#    else:                  M_REG = dynamics.M_REG0(nlm_dummy, D, orireg_nu0, orireg_expo0) # use custom regularization with user defined "nu" and "expo"
#    
#    M_CDRX   = dynamics.M_CDRX(nlm_dummy)             if ( Lambda0 is not None) else M_zero
#    M_LROT   = dynamics.M_LROT(nlm_dummy, D, W, iota) if (    iota is not None) else M_zero
#    M_DDRXGF = dynamics.M_DDRXGF(nlm_dummy, S)        if (GammaGF0 is not None) else M_zero # DDRX, grad flow version
#    
#    ### Process rate factors 
#    
#    Gamma0_   =   Gamma0(ugrad=ugrad) if callable(Gamma0)   else Gamma0
#    GammaGF0_ = GammaGF0(ugrad=ugrad) if callable(GammaGF0) else GammaGF0
#    Lambda0_  =  Lambda0(ugrad=ugrad) if callable(Lambda0)  else Lambda0
#    
#    ### Euler integration

#    def ODE(t, nlm):
#        M = M_LROT + M_REG
#        if  Lambda0_ is not None: M += Lambda0_*M_CDRX
#        if GammaGF0_ is not None: M += GammaGF0_*M_DDRXGF
#        if   Gamma0_ is not None: M += Gamma0_*dynamics.M_DDRX(nlm, S)
#        return np.matmul(M, nlm)

#    if verbose: print('DK=%s :: L=%i :: Nt=%i :: dt=%.1e'%(DK['type'],L,Nt,dt))
#    nlm = solve_ivp(ODE, (0, time[-1]), nlm0, t_eval=time, vectorized=False, **kwargs).y.T # CPO state along trajectory
#    return nlm, F, time, ugrad
    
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

