# N. M. Rathmann <rathmann@nbi.ku.dk>, 2023-

"""
Given two ODFs of orthogonal axes (coefficients blm and nlm), 
calculate ODF of the third axis (coefficients vlm) using their approximated joint ODF
"""

import sys, os, copy, code # code.interact(local=locals())
import numpy as np

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

from specfabpy import state, moments
from specfabpy import plotting as sfplt

#----------------------
# Idealized structure tensors
#----------------------

Ll = 2
x,y,z = np.eye(3) # Cartesian vectors
x2,y2,z2 = [state.nlm_ideal(ei,0,Ll) for ei in (x,y,z)]
G2xy = state.nlm_ideal(z,np.pi/2,Ll)
G2yz = state.nlm_ideal(x,np.pi/2,Ll)

Lh = 4
x4,y4,z4 = [state.nlm_ideal(ei,0,Lh) for ei in (x,y,z)]
G4xy = state.nlm_ideal(z,np.pi/2,Lh)
G4yz = state.nlm_ideal(x,np.pi/2,Lh)

a2_pairs = ((x2,y2), (y2,z2), (G2xy,z2), (G2yz,x2))
a4_pairs = ((x4,y4), (y4,z4), (G4xy,z4), (G4yz,x4))

#----------------------
# Plot
#----------------------

def plot(L, pairs):

    scale = 2.5
    fig = plt.figure(figsize=(2*scale,3*scale))
    gs = gridspec.GridSpec(4,3)
    a = 0.00
    gs.update(**{'left':a, 'right':1-a, 'top':0.99, 'bottom':0.07, 'wspace':0.1, 'hspace':0.5})

    for ii, (blm, nlm) in enumerate(pairs):

        geo, prj = sfplt.getprojection(rotation=45, inclination=45)
        axi = [plt.subplot(gs[ii, jj], projection=prj) for jj in range(3)]

        lm, nlm_len = state.get_lm(L)
        if L==2: 
            vlm = state.a2_to_nlm(moments.a2_orth(blm,nlm))
            lvlset = (np.arange(0.05, 0.351, 0.05), lambda x,p:'%.1f'%x)
        if L==4: 
            vlm = state.a4_to_nlm(moments.a4_orth(blm,nlm))
            lvlset = (np.arange(0.15, 0.451, 0.05), lambda x,p:'%.1f'%x)

        sfplt.plotODF(blm, lm, axi[0], cblabel=r'$b$', lvlset=lvlset)
        sfplt.plotODF(nlm, lm, axi[1], cblabel=r'$n$', lvlset=lvlset)
        sfplt.plotODF(vlm, lm, axi[2], cblabel=r'$v$', lvlset=lvlset)
        for ax in axi:
            ax.set_global()
            sfplt.plotcoordaxes(ax, geo, axislabels='xi')

    fout = 'vlm-L%i.png'%(L)
    print('Saving %s'%(fout))
    plt.savefig(fout, dpi=150, pad_inches=0.1, bbox_inches='tight')

plot(2, a2_pairs)
plot(4, a4_pairs)
