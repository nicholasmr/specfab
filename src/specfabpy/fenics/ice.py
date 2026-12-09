# N. M. Rathmann <rathmann@nbi.ku.dk>, 2022-

import numpy as np
import matplotlib.tri as tri
from dolfin import *
from .CPO import CPO
from .. import parameters as sfparams, utils, moments, viscoplastic, elastic, waveprop
from .rheology import Orthotropic, Isotropic

class IceFabric(CPO):

    AQ_DDRX__L23_EDC = sfparams.ice['DDRX']['L23_EDC'] # EDC calibration by Lilien et al., 2023, p7
    AQ_DDRX__L23_lab = sfparams.ice['DDRX']['L23_lab'] # Lab calibration by Lilien et al., 2023, p7
    
    
    def __init__(self, mesh, boundaries, *args, **kwargs): 

        ### Init
        super().__init__(mesh, boundaries, *args, **kwargs) # kwargs are used to initialize CPO class (passthrough)
        self.initialize() # as isotropic
        self.set_BCs([], [], []) # no BCs
        
        ### Viscoplastic params
        self.gEi, self.alpha, self.gn                   = sfparams.ice['viscoplastic']['LTS'] # (grain enhancements, taylor--sachs weight, grain powerlaw exponent) 
        self.Emin_CAFFE, self.Emax_CAFFE, self.gn_CAFFE = sfparams.ice['viscoplastic']['CAFFE']
        self.Emin_DECAF, self.Emax_DECAF, self.gn_DECAF = sfparams.ice['viscoplastic']['DECAF']

        ### Elastic params
        self.Lame_grain = elastic.Cij_to_Lame_tiso(sfparams.ice['elastic']['Bennett1968']) 
        self.rho = sfparams.ice['density']


    def Ei(self, ei=(), model='LTS', to_numpy=False, elebased=False):
    
        ### Bulk enhancement factors wrt axes ei=(e1,e2,e3)

        nlm_np, mi_np, numdofs = (self.nlm0_np, self.mi0_np, self.numdofs0) if elebased else (self.nlm_np, self.mi_np, self.numdofs)

        if   len(ei) == 0:          ei = mi_np.swapaxes(0,1) # use CPO eigenframe (mi[node,i,xyz]) so that Ei are eigenenhancements
        elif len(ei[0].shape) == 1: ei = utils.ei_tile(ei, numdofs) # ei[i][node,xyz] = (e1[node,xyz], e2, e3)

        if model == 'LTS':
            if self.gn != 1: raise ValueError('Ice.Ei(): only gn = 1 (linear viscous grains) is supported')
            if not(0 <= self.alpha <= 1): raise ValueError('Ice.Ei(): alpha should be between 0 and 1')
            Ei_np = viscoplastic.Ei_tiso_arr(nlm_np, *ei, self.gEi, self.alpha, self.gn).T # -> [Voigt index i, node]
            Ei_np[Ei_np < 0] = 1e-2 # fix if needed (typically due to truncation error)
        elif model == 'DECAF':
            Ei_np = viscoplastic.Ei_DECAF_arr(nlm_np, *ei, self.Emin_DECAF, self.Emax_DECAF, self.gn_DECAF).T # -> [Voigt index i, node]
        else:
            raise ValueError('Ice.Ei(): model "%s" not supported'%(model))

        Ei = [self.np_to_elebased(Ei_np[kk]) for kk in range(6)] if elebased else [self.np_to_nodalbased(Ei_np[kk]) for kk in range(6)]
        return [self.to_numpy(Ei[kk]) for kk in range(6)] if to_numpy else Ei
       
       
    def E_CAFFE(self, u, D=None, to_numpy=False, elebased=False):

        ### CAFFE model

        G, T = (self.G0, self.T0) if elebased else (self.G, self.T)
        if D is None: D3_np = self.mat3d(project(sym(grad(u)), G, **self.kw_project).vector()[:], elebased=elebased)
        else:         D3_np = project(D, T).vector().get_local().reshape((-1, 3, 3))
        nlm_np = self.nlm0_np if elebased else self.nlm_np
        
        E_np = viscoplastic.E_CAFFE_arr(nlm_np, D3_np, self.Emin_CAFFE, self.Emax_CAFFE, self.gn_CAFFE)
        E = self.np_to_elebased(E_np) if elebased else self.np_to_nodalbased(E_np)
        return self.to_numpy(E) if to_numpy else E
       
            
    def E_EIE(self, u, n, q=None, dim=2, Ei=None, to_numpy=False, elebased=False):

        ### Equivalent isotropic enhancement factor (EIE) 

        if q is None: q = -n-1 # ideal solution
        D = sym(grad(u))
        if dim==2: D = as_tensor(utils.mat3d(D, self.modelplane)) # 2x2 to 3x3 strain-rate tensor
        
        ort = Orthotropic(n=Constant(n))
        iso = Isotropic(n=Constant(n))

        if Ei is None: Ei = self.Ei(model='LTS', elebased=elebased)
        mi = self.mi0 if elebased else self.mi
        epsE_ort = sqrt(inner(ort.C_inv(D, mi, Ei), D)) # effective strain rate
        epsE_iso = sqrt(inner(iso.C_inv(D),D))
        EIE = (epsE_ort/epsE_iso)**(q) # equivalent isotropic enhancement factor
        E = project(EIE, self.R0 if elebased else self.R)
        return self.to_numpy(E) if to_numpy else E


    def shearfrac_SSA(self, u2, to_numpy=False):

        ### Shear fraction for SSA flows (Graham et al., 2018)

        if self.modelplane in ('xy','yz'):
            z = as_vector([0,0,1])
            u3 = as_vector([u2[0],u2[1],0])
            
        elif self.modelplane == 'xz':
            z = as_vector([0,1,0])
            u3 = as_vector([u2[0],0,u2[1]])
        
        omghatD = z # if SSA
        q = cross(u3, omghatD) # normal
#        n = project(q/sqrt(dot(q,q)), Qv) # normalize
        n = q/sqrt(dot(q,q)) # normalize
        
        D2 = sym(grad(u2))
        D3 = as_tensor(utils.mat3d(D2, self.modelplane)) # 3x3 strain-rate tensor
        
        F = dot(D3,n) - dot(n,dot(D3,n))*n - dot(omghatD,dot(D3,n))*omghatD 
        eps_prime = sqrt(dot(F,F)) # eqn (7) 
        
        eps_E = sqrt(inner(D3,D3)/2)
        Q = self.R0
        gamma = project(eps_prime/eps_E, Q) # shear fraction; normalized by effective strain rate
        if to_numpy: gamma = self.to_numpy(gamma)
                
        return (gamma, u3, D3, n, Q)
        

    def chi(self, u2, to_numpy=False):

        ### Fabric compatibility measure chi (elementwise)

        gam, u3, D3, n, Q = self.shearfrac_SSA(u2)
        gam_np = gam.vector().get_local()
        D_np = project(D3/sqrt(inner(D3,D3)), self.T0).vector().get_local().reshape((-1,3,3)) # normalized, [element,3,3]
        N = outer(n,n) # shear plane normal
        N_np = project(N/sqrt(inner(N,N)), self.T0).vector().get_local().reshape((-1,3,3)) # normalized, [element,3,3]

        ### Construct chi elementwise

        chi_np = np.zeros((self.numdofs0))

        for nn in self.dofs0: 
            
            a2 = moments.a2(self.nlm0_np[nn,:])
            a2 /= np.linalg.norm(a2) 
            
            Dc = 1 - 2*self.coaxiality(D_np[nn], a2)
            Nc = 1 -   self.coaxiality(N_np[nn], a2)/np.sin(np.deg2rad(45))
            chi_np[nn] = np.sqrt((1-gam_np[nn])*Dc**2 + gam_np[nn]*Nc**2)

        chi = Function(Q) # elebased
        chi.vector()[:] = chi_np[:]
        return self.to_numpy(chi) if to_numpy else chi


    def coaxiality(self, A, B):

        ### Measure of coaxiality between A and B
    
        C = np.matmul(A,B) - np.matmul(B,A) # commutator
        C2 = np.linalg.norm(C) # Frobenius (two) norm: sqrt(C^T : C)
        coaxiality = C2
        return coaxiality


    def Vi_elastic(self, *p, theta,phi, alpha=1):
    
        nlm = self.get_nlm(*p)
        vS1, vS2, vP = waveprop.Vi_elastic_tiso(nlm, alpha,self.Lame_grain,self.rho, theta,phi) # calculate elastic phase velocities using specfab
        return (vP, vS1, vS2)
               
