# N. M. Rathmann <rathmann@nbi.ku.dk>, 2022-

"""
Firedrake port of the FEniCS ice class (../fenics/ice.py)

NOTICE: E_EIE(), shearfrac_SSA(), chi(), coaxiality() and Vi_elastic() of the FEniCS class are not included
"""

import numpy as np
from firedrake import *
from .CPO import CPO
from .. import parameters as sfparams, utils, viscoplastic, elastic

class IceFabric(CPO):

    AQ_DDRX__L23_EDC = sfparams.ice['DDRX']['L23_EDC'] # EDC calibration by Lilien et al., 2023, p7
    AQ_DDRX__L23_lab = sfparams.ice['DDRX']['L23_lab'] # Lab calibration by Lilien et al., 2023, p7


    def __init__(self, mesh, boundaries, *args, **kwargs):

        ### Init
        super().__init__(mesh, boundaries, *args, **kwargs) # args and kwargs are used to initialize CPO class (passthrough)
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
        if D is None: D3_np = self.mat3d(project(sym(grad(u)), G, **self.kw_project).dat.data_ro)
        else:         D3_np = project(D, T, **self.kw_project).dat.data_ro.reshape((-1, 3, 3))
        nlm_np = self.nlm0_np if elebased else self.nlm_np

        E_np = viscoplastic.E_CAFFE_arr(nlm_np, D3_np, self.Emin_CAFFE, self.Emax_CAFFE, self.gn_CAFFE)
        E = self.np_to_elebased(E_np) if elebased else self.np_to_nodalbased(E_np)
        return self.to_numpy(E) if to_numpy else E
