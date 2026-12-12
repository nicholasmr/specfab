# N. M. Rathmann <rathmann@nbi.ku.dk>, 2024-

import numpy as np 
from .constants import *
#from .defaultsettings import *

from specfabpy.fenics.ice import *
from specfabpy import state, viscoplastic, utils

class Fabric(IceFabric):

    """
    Fabric evolution
    """

    def __init__(self, mesh, *args, **kwargs):

        ### Save arguments
        self.__dict__.update(kwargs)

        ### Set fields
        if self.fabdyn not in ['LROT','DDRX']:
            raise ValueError('Fabric(): "fabdyn" must be either LROT or DDRX')
        self.symframe = -1

        ### Init
        kw_init = dict(L=self.L, modelplane=self.modelplane, realreg_nu=self.nu_realspace, orireg_nu_mul=self.nu_multiplier)
        super().__init__(mesh.mesh, mesh.boundaries, **kw_init)
        self.gEi, self.alpha, self.gn = self.Eij_grain, kwargs['alpha'], self.n_grain # IceFabric sets package defaults; use configured grain parameters
        self.set_isotropic_BCs([DOM_ID__IN,]) # isotropic CPO on inflow boundary

    def evolve(self, u, S, T, dt, *args, **kwargs):
        Gamma0 = None if self.fabdyn == 'LROT' else self.ArrheniusActivation(u, T, *self.AQ_DDRX__L23_lab)
        super().evolve(u, S, dt, iota=+1, Gamma0=Gamma0) # updates fabric state vector (and calls update_aux)

