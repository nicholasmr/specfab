# N. M. Rathmann <rathmann@nbi.ku.dk>, 2023-

import sys, os, code # code.interact(local=locals())
import numpy as np
from specfabpy import state, viscoplastic as vp

L = 8
lm, nlm_len = state.get_lm(L) 

m, t, t2 = np.array([0,0,1]), np.array([1,0,0]), np.array([0,1,0])
p, q = (m+t)/np.sqrt(2), (m-t)/np.sqrt(2)
mm, mt, pq = np.tensordot(m,m, axes=0), np.tensordot(m,t, axes=0), np.tensordot(p,q, axes=0)

def Eij_maps_tranisotropic(X,Y, paramcombo, nlm=None, Ecc=None, Eca=None, alpha=None, n_grain=1):

    X_map, Y_map = np.meshgrid(X, Y, indexing='xy')

    size = (len(Y),len(X))
    Emm_map, Emt_map, Epq_map = np.zeros(size), np.zeros(size), np.zeros(size)

    if nlm is None: nlm = state.nlm_ideal(m, 0, L) # assume unidirectional in z
    else: pass

    for ii,y in enumerate(Y):
        for jj,x in enumerate(X):
        
            if paramcombo == 'Taylor':
                Ecc   = x
                Eca   = y                
                alpha = 1
            elif paramcombo == 'Sachs':
                Ecc   = x
                Eca   = y            
                alpha = 0
            elif paramcombo == 'Mixed':
                alpha = x
                Eca   = y
            else:
                raise ValueError('argument "paramcombo" not understood')
                
            grain_params = ((Ecc,Eca), alpha, n_grain)
            
            Emm_map[ii,jj] = vp.Evw_tiso(nlm, m,m, *grain_params)
            Emt_map[ii,jj] = vp.Evw_tiso(nlm, m,t, *grain_params)
            Epq_map[ii,jj] = vp.Evw_tiso(nlm, p,q, *grain_params)
            
            
    return Emm_map, Emt_map, Epq_map, X_map, Y_map
    
    
def Eij_maps_orthotropic(X,Y, paramcombo, Eii_grain=None, n_grain=1):

    X_map, Y_map = np.meshgrid(X, Y, indexing='xy')

    size = (len(Y),len(X))
    Emm_map, Emt_map, Epq_map = np.zeros(size), np.zeros(size), np.zeros(size)

    Eij_grain = np.ones(6)

    qlm_1 = state.nlm_ideal(t, 0, L) # b unidir
    qlm_2 = state.nlm_ideal(m, 0, L) # n unidir
    qlm_3 = state.nlm_ideal(t2, 0, L) # v unidir
    
#    qlm_3 = 0*qlm_1 # infer from qlm_1 and qlm_2

#    code.interact(local=locals())

    for ii,y in enumerate(Y):
        for jj,x in enumerate(X):

#            Eij_grain[1] = x
#            Eij_grain[[5]] = y # n-b shear
            
            Eij_grain[[0,1,2]] = x
            Eij_grain[5] = y # n-b shear

            if paramcombo == 'Sachs':
                alpha = 0
        
            elif paramcombo == 'Taylor':
                alpha = 1

            elif paramcombo == 'Mixed':
                Eij_grain[[0,1,2]] = Eii_grain
                Eij_grain[5] = y # n-b shear
                alpha = x
                
            else:
                raise ValueError('argument "paramcombo" not understood')
                
            grain_params = (Eij_grain, alpha, n_grain)

            if 1:            
                Emm_map[ii,jj] = vp.Evw_ortho(qlm_1,qlm_2,qlm_3, m,m, *grain_params)
                Emt_map[ii,jj] = vp.Evw_ortho(qlm_1,qlm_2,qlm_3, m,t, *grain_params)
            
    grain_params_iso = ((1,1,1, 1,1,1), alpha, n_grain)
    print('%s isotropic mm:'%(paramcombo), vp.Evw_ortho(qlm_1,qlm_2,qlm_3, m,m, *grain_params_iso))
    print('%s isotropic mt:'%(paramcombo), vp.Evw_ortho(qlm_1,qlm_2,qlm_3, m,t, *grain_params_iso))
            
    return Emm_map, Emt_map, Epq_map, X_map, Y_map

