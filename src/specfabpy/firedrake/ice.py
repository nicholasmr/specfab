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

    AQ_DDRX__L23_EDC = parameters['ice']['DDRX']['L23_EDC'] # EDC calibration by Lilien et al., 2023, p7
    AQ_DDRX__L23_lab = parameters['ice']['DDRX']['L23_lab'] # Lab calibration by Lilien et al., 2023, p7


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

        if   len(ei) == 0:          ei = self.mi_np.swapaxes(0,1) # use CPO eigenframe (mi[node,i,xyz]) so that Ei are eigenenhancements
        elif len(ei[0].shape) == 1: ei = utils.ei_tile(ei, self.numdofs) # ei[i][node,xyz] = (e1[node,xyz], e2, e3)

        if model == 'LTS':
            if self.gn != 1: raise ValueError('Ice.Ei(): only gn = 1 (linear viscous grains) is supported')
            if not(0 <= self.alpha <= 1): raise ValueError('Ice.Ei(): alpha should be between 0 and 1')
            Ei_np = viscoplastic.Ei_tiso_arr(self.nlm_np, *ei, self.gEi, self.alpha, self.gn) # [node, Voigt index 1--6]
            # Set erroneously negative E_ij to a very small value (flow inhibiting), since can be slightly
            # negative when it should be very small but positive if truncation L is not large enough in transient CPO modelling
            Ei_np[Ei_np < 0] = 1e-2

        elif model == 'DECAF':
            Ei_np = viscoplastic.Ei_DECAF_arr(self.nlm_np, *ei, self.Emin_DECAF, self.Emax_DECAF, self.gn_DECAF) # [node, Voigt index 1--6]

        else:
            raise ValueError('Ice.Ei(): model "%s" not supported'%(model))

        Ei = [Function(self.R) for _ in range(6)]
        for kk in range(6): Ei[kk].dat.data[:] = Ei_np[:,kk]
        if   elebased: return [self.to_elebased(Ei[ii]) for ii in range(6)]
        elif to_numpy: return [self.to_numpy(Ei[ii])    for ii in range(6)]
        else:          return Ei


    def E_CAFFE(self, u, D=None, to_numpy=False, elebased=False):

        ### CAFFE model (Placidi et al., 2010)

        if D is None: D3 = self.mat3d(project(sym(grad(u)), self.G, **self.kw_project).dat.data_ro)
        else:         D3 = project(D, self.T, **self.kw_project).dat.data_ro.reshape((-1, 3, 3))

        E = Function(self.R)
        E.dat.data[:] = viscoplastic.E_CAFFE_arr(self.nlm_np, D3, self.Emin_CAFFE, self.Emax_CAFFE, self.gn_CAFFE)[:]
        if elebased: return self.to_elebased(E)
        else:        return self.to_numpy(E) if to_numpy else E

