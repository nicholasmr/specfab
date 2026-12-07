# N. M. Rathmann <rathmann@nbi.ku.dk>, 2024-

"""
Plot effect of regularization on power spectrum
"""

import sys, os, copy, code # code.interact(local=locals())
import numpy as np

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib import rcParams, rc

from specfabpy import state, kinematics
from specfabpy.integrate import lagrangianparcel
from specfabpy import plotting as sfplt
FS = sfplt.setfont_tex(fontsize=12)
FSAX = FS+0

#---------------------
# Setup
#---------------------

Nt = 100 
strain_target = -0.97
DK = dict(type='ps', axis=2, tau=1, q=0) 

#---------------------
# Fabric evolution
#---------------------

args = (DK, strain_target)
kw   = dict(Nt=Nt, iota=+1)

L = 16
lm1, nlm_len = state.get_lm(L)
nlm1, F, *_    = lagrangianparcel(*args, L, **kw, nu_mul=1) 
nlm1_noreg, *_ = lagrangianparcel(*args, L, **kw, nu_mul=0) 

Ll = 8
lm2, nlm_len = state.get_lm(Ll)
nlm2, *_       = lagrangianparcel(*args, Ll, **kw, nu_mul=1) 
nlm2_noreg, *_ = lagrangianparcel(*args, Ll, **kw, nu_mul=0) 

nlm_pole = state.nlm_idealz(0, L) # z delta function
Sl_pole, Lrng = state.powerspectrum(nlm_pole, L)

for kk, tt in enumerate((20,60)):
#for kk, tt in enumerate((20,)):

    ### Setup figure

    scale=0.9
    fig = plt.figure(figsize=(4.5*scale,3.8*scale))
    gs = gridspec.GridSpec(2, 3, width_ratios=[3,1,1], wspace=0.12, hspace=1.0, \
        bottom=0.28, top=0.94, left=0.155, right=0.99)

    ax = fig.add_subplot(gs[:,0])
    
    geo, prj = sfplt.getprojection(rotation=60-2*90, inclination=50)
    ax_ODF = [fig.add_subplot(gs[int(np.floor(ii/2)), 1+ii%2], projection=prj) for ii in range(4)]
    for ii in range(4): ax_ODF[ii].set_global()

    ### Plot power spectra

    Sl1, Lrng1 = state.powerspectrum(nlm1[tt], L)
    Sl2, Lrng2 = state.powerspectrum(nlm2[tt], Ll)
    Sl1_noreg, Lrng_noreg1 = state.powerspectrum(nlm1_noreg[tt], L)
    Sl2_noreg, Lrng_noreg2 = state.powerspectrum(nlm2_noreg[tt], Ll)

    h = ax.semilogy(Lrng1, Sl1, ls='-', c=sfplt.c_dpurple, label=r'$L=%i$ + reg.'%(L))
    h = ax.semilogy(Lrng2, Sl2, ls='-', c=sfplt.c_dgreen, label=r'$L=%i$ + reg.'%(Ll))

    ax.semilogy(Lrng, Sl_pole, '--', c='k', lw=1.5, label=r'$n(\vu{r})=\delta(\vu{r}-\vu{z})$')

    h = ax.semilogy(Lrng_noreg1, Sl1_noreg, ls=':', c=sfplt.c_purple, label=r'$L=%i$'%(L))
    h = ax.semilogy(Lrng_noreg2, Sl2_noreg, ls=':', c=sfplt.c_green, label=r'$L=%i$'%(Ll))

    # Set figure axes etc.
    ax.set_xlabel('$l$')
    ax.set_ylabel('$S(l)/S(0)$')
    ax.set_ylim([1e-3,2])
    ax.set_xticks(np.arange(0,21,4))
    ax.set_xlim([0,np.amax([10,L])])
    ax.grid()
    legkw = {'frameon':False, 'fancybox':False, 'edgecolor':'k', 'columnspacing':1, 'handlelength':1.2, 'labelspacing':0.2}
    hleg = ax.legend(loc=3, fontsize=FS, ncol=2, bbox_to_anchor=(-0.25,-0.49), **legkw)

    ### Plot ODFs

    lvlset = [np.linspace(0,1,9), lambda x,p:'%.0f'%x]
    kw1 = dict(lvlset=lvlset, cblabel=r'$n(\vu{r})$', cblabelpad=0, cbtickintvl=8)

    ax = ax_ODF[0]
    sfplt.plotODF(nlm1[tt,:], lm1, ax=ax, cmap='Purples', **kw1)
    sfplt.plotcoordaxes(ax, geo, fontsize=FSAX, color='k', axislabels='vuxi')
    ax.set_title(r'$L=%i$ + reg.'%(L), fontsize=FS, pad=5)
    
    ax = ax_ODF[1]
    sfplt.plotODF(nlm1_noreg[tt,:], lm1, ax=ax, cmap='Purples', **kw1)
    sfplt.plotcoordaxes(ax, geo, fontsize=FSAX, color='k', axislabels='vuxi')
    ax.set_title(r'$L=%i$'%(L), fontsize=FS, pad=5)

    ax = ax_ODF[2]
    sfplt.plotODF(nlm2[tt,:], lm2, ax=ax, cmap='Greens', **kw1)
    sfplt.plotcoordaxes(ax, geo, fontsize=FSAX, color='k', axislabels='vuxi')
    ax.set_title(r'$L=%i$ + reg.'%(Ll), fontsize=FS, pad=5)
    
    ax = ax_ODF[3]
    sfplt.plotODF(nlm2_noreg[tt,:], lm2, ax=ax, cmap='Greens', **kw1)
    sfplt.plotcoordaxes(ax, geo, fontsize=FSAX, color='k', axislabels='vuxi')
    ax.set_title(r'$L=%i$'%(Ll), fontsize=FS, pad=5)

    ### Parcel plot
        
    W = 0.18
    ax1 = plt.axes([0.4 - kk*0.09, 0.29, W,W], projection='3d')
#    ax1.patch.set_visible(False)
    kw = dict(azim=35, axscale=1, axislabels=True, drawinit=True, fonttex=True, lw=0.75, colorinit=sfplt.c_dred)
    sfplt.plotparcel(ax1, F[tt], **kw)
    eps = kinematics.F_to_strain(F[tt])
    ax1.set_title('$\epsilon_{zz}=%.1f$'%(eps[-1,-1]), fontsize=FS, pad=-2)

    ### Save figure

    fout = 'regularization-powerspectrum-%i.pdf'%(tt)
    print('Saving %s'%(fout))
    plt.savefig(fout, dpi=200)
    plt.close()
                
