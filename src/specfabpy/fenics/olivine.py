# N. M. Rathmann <rathmann@nbi.ku.dk>, 2022-

#import copy, code # code.interact(local=locals())
import numpy as np
import matplotlib.tri as tri
from dolfin import *

from .. import utils, state, viscoplastic, elastic, waveprop
from .. import parameters as sfparams
from .CPO import CPO as fenics_CPO
from .FSE import FSE as fenics_FSE

class OlivineFabric():

    """
    Supports both SDM and FSE representations of CPO (see enable_* flags)
    """

    def __init__(self, mesh, boundaries, *args, fabrictype='A', enable_SDM=True, enable_FSE=True, **kwargs): 
                    
        self.mesh, self.boundaries = mesh, boundaries
        self.enable_SDM = enable_SDM
        self.enable_FSE = enable_FSE
        self.iota_n, self.iota_b = +1, -1
        
        Cij = sfparams.olivine['elastic']['Abramson1997']
        rho = sfparams.olivine['density']

        self.fabrictype = fabrictype # only spatio-temporal constant type allowed for now        
        if self.fabrictype not in ['A', 'B', 'C']:
            raise ValueError('Fabric type "%s" not among supported types "A", "B", "C"'%(fabrictype))

        for key in ['SDM_n', 'SDM_b']:
            SDM = fenics_CPO(self.mesh, self.boundaries, *args, **kwargs)
            SDM.initialize(sr=None) # isotropic
            SDM.set_BCs([], [], []) # no BCs
            setattr(self, key, SDM)
        
        if self.enable_FSE: 
            self.FSE = fenics_FSE(mesh, boundaries)

        self.L = self.SDM_n.L
        self.lm, self.nlm_len = state.get_lm(self.L)
        self.set_elastic_params(Cij=Cij, rho=rho)

#        if alpha > 0:    raise ValueError('Only Sachs (alpha = 1) homogenization is supported.')
#        if n_grain != 1: raise ValueError("Only linear-viscous grain rheology (n'=1) is supported.")
#        # Grain enhancement factors w.r.t. {q1,q2,q3} = {b,n,v} axes.
#        # Set Enb >> 1 to make n--b slip system comparatively soft.
#        # E.g.: self.Ei_grain = (1,1,1, 1,1,Enb) # Voigt order: (Ebb, Enn, Evv, Env, Ebv, Enb)
        self.gEi, self.alpha, self.gn = sfparams.olivine['viscoplastic']['LS'] # (grain enhancements, taylor--sachs weight, grain powerlaw exponent) 


    def set_state(self, sb, sn, interp=True):
        if interp:
            raise ValueError('OlivineFabric.set_state() supports only setting function space vars, not interpolating expressions or constants.')
        else:
            self.SDM_b.set_state(sb)
            self.SDM_n.set_state(sn)


    def get_state(self, *p):
        return (self.SDM_n.get_nlm(*p), self.SDM_b.get_nlm(*p))


    def initialize(self):
        self.SDM_n.initialize() # isotropic
        self.SDM_b.initialize() # isotropic
        
        
    def get_FSE(self, *p):
        return self.FSE.eigenframe(*p)
        
        
    def pfJ(self, *args, **kwargs):
        return self.SDM_n.pfJ(*args, **kwargs)
        
        
    def set_isotropic_BCs(self, *args, **kwargs):
        self.SDM_n.set_isotropic_BCs(*args, **kwargs)
        self.SDM_b.set_isotropic_BCs(*args, **kwargs)
        
        
    def evolve(self, u, S, dt, **kwargs):
        if self.enable_SDM:
            self.SDM_n.evolve(u, S, dt, iota=self.iota_n, **kwargs)
            self.SDM_b.evolve(u, S, dt, iota=self.iota_b, **kwargs)
        if self.enable_FSE: 
            self.FSE.evolve(u, dt)
            
            
    def solvesteady(self, *args, **kwargs):
        self.SDM_n.solvesteady(*args, iota=self.iota_n, **kwargs)
        self.SDM_b.solvesteady(*args, iota=self.iota_b, **kwargs)
            
            
    def set_elastic_params(self, Cij=None, rho=None):
        if Cij is not None: 
            # Lame_grain = (lam11,lam22,lam33, lam23,lam13,lam12, mu1,mu2,mu3) w.r.t. mi' axes
            l = np.concatenate(([None], elastic.Cij_to_Lame_ortho(Cij))) # prepend "None" for easy indexing
            # (1,2,3, 4,5,6, 7,8,9)
            # Lame_grain should be (lam_bb,lam_nn,lam_vv, lam_nv,lam_bv,lam_nb, mu_b,mu_n,mu_v)
            if self.fabrictype == 'A': l = l[1:] # already correct order since (b,n,v)=(m1',m2',m3') for A-type
            if self.fabrictype == 'B': l = elastic.Lame_olivine_A2X(l,'B') #[l[3],l[2],l[1], l[6],l[5],l[4], l[9],l[8],l[7]] # (b,n,v)=(m3',m2',m1')
            if self.fabrictype == 'C': l = elastic.Lame_olivine_A2X(l,'C') #[l[3],l[1],l[2], l[6],l[4],l[5], l[9],l[7],l[8]] # (b,n,v)=(m3',m1',m2')
            self.Lame_grain = l
        if rho is not None: 
            self.rho = rho
            
            
    def Ei(self, ei=(), model='LTS', to_numpy=False, elebased=False):
    
        ### Bulk enhancement factors wrt axes ei=(e1,e2,e3)
        
        if   len(ei) == 0:          ei = self.SDM_n.mi_np.swapaxes(0,1) # use CPO eigenframe (mi[node,i,xyz]) so that Ei are eigenenhancements
        elif len(ei[0].shape) == 1: ei = utils.ei_tile(ei, self.SDM_n.numdofs) # ei[i][node,xyz] = (e1[node,xyz], e2, e3)

        if model == 'LTS':
            if self.gn != 1: raise ValueError('Ice.Ei(): only gn = 1 (linear viscous grains) is supported')
            if not(0 <= self.alpha <= 1): raise ValueError('Ice.Ei(): alpha should be between 0 and 1')
            Ei_np = viscoplastic.Ei_ortho_arr(self.SDM_b.nlm_np, self.SDM_n.nlm_np, 0*self.SDM_n.nlm_np, *ei, self.gEi, self.alpha, self.gn) # [node, Voigt index 1--6]
            # Set erroneously negative E_ij to a very small value (flow inhibiting), since can be slightly 
            # negative when it should be very small but positive if truncation L is not large enough in transient CPO modelling
            Ei_np[Ei_np < 0] = 1e-2 

        else:
            raise ValueError('Ice.Ei(): model "%s" not supported'%(model))

        Ei = [Function(self.SDM_n.R) for _ in range(6)]
        for kk in range(6): Ei[kk].vector()[:] = np.ascontiguousarray(Ei_np[:,kk]) # dolfin ignores strides of non-contiguous arrays
        if   elebased: return [self.SDM_n.to_elebased(Ei[ii]) for ii in range(6)]
        elif to_numpy: return [self.SDM_n.to_numpy(Ei[ii])    for ii in range(6)]
        else:          return Ei
        
            
    def Vi_elastic(self, *p, theta,phi, alpha=1):
        alpha = 1 # only strain homogenization is so far supported (alpha=1)
        nlm, blm = self.get_state(*p)
        vlm = 0*nlm # estimate from joint ODF (nlm and blm) if zero
        vS1, vS2, vP = waveprop.Vi_elastic_ortho(blm, nlm, vlm, alpha,self.Lame_grain,self.rho, theta,phi) # calculate elastic phase velocities using specfab
        return (vP, vS1, vS2)
        
        
    def Vi_elastic_iso(self, alpha=1):
        alpha = 1
        theta,phi = 0,0
        nlm = blm = vlm = [1/np.sqrt(4*np.pi)] + [0]*(self.nlm_len-1)
        vS1, vS2, vP = waveprop.Vi_elastic_ortho(blm, nlm, vlm, alpha,self.Lame_grain,self.rho, theta,phi)
        return (vP, vS1, vS2)

