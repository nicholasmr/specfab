# N. M. Rathmann <rathmann@nbi.ku.dk>, 2022-

import sys, os, copy, code # code.interact(local=locals())
import numpy as np

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.animation import FuncAnimation

from specfabpy import state
from specfabpy.integrate import lagrangianparcel
from specfabpy import plotting as sfplt

FS = sfplt.setfont_tex(fontsize=12, texfont='pazo')

#---------------------
# FABRIC EVOLUTION
#---------------------

L = 20 
lm, nlm_len = state.get_lm(L)

Nt = 99
#Nt = 5   # debug
strain_target = -0.97
DK = dict(type='ps', axis=2, tau=1, q=0)
nlm_reg,   *_ = lagrangianparcel(DK, strain_target, L, Nt=Nt, iota=1, nu_mul=1) # LROT with calibrated high-L regularization
nlm_noreg, *_ = lagrangianparcel(DK, strain_target, L, Nt=Nt, iota=1, nu_mul=0) # LROT without (or tiny) regularization

#---------------------
# PLOT FRAMES
#---------------------

scale=0.85
fig = plt.figure(figsize=(7*scale,3*scale))
PAD = 0.15
W, H = fig.get_size_inches()
gs = gridspec.GridSpec(1, 3, width_ratios=[1.5,1,1], wspace=0.25, left=5*PAD/W, right=1-1*PAD/W, bottom=4*PAD/H, top=1-2*PAD/H)
geo, prj = sfplt.getprojection(rotation=55-90, inclination=50)
    
def frame(tt):

    fig.clf()
    
    ### Plot power spectra

    ax = fig.add_subplot(gs[0,0])
    Sl_model_reg,   Lrange = state.powerspectrum(nlm_reg[tt,:], L)
    Sl_model_noreg, Lrange = state.powerspectrum(nlm_noreg[tt,:], L)
    h = ax.semilogy(Lrange, Sl_model_noreg, ls='-', c='#a50f15', label=r'LROT')
    h = ax.semilogy(Lrange, Sl_model_reg,   ls='-', c='#006d2c', label=r'LROT + REG')
        
    # Delta spectrum
    Sl_dirac, Lrange = state.powerspectrum(state.nlm_idealz(0,L), L) # delta func
    ax.semilogy(Lrange, Sl_dirac, '--', c='k', lw=1.5, label=r'Delta func.')  
    
    # Set figure axes etc.
    ax.set_xlabel('$l$')
    ax.set_ylabel('$S(l)/S(0)$')
    ax.set_ylim([1e-3,10])
    ax.set_xticks(np.arange(0,21,2))
    ax.set_xlim([0,np.amax([10,L])])
    ax.grid()
    legkwargs = {'frameon':True, 'fancybox':False, 'edgecolor':'k', 'handlelength':1.9, 'labelspacing':0.2}
    hleg = ax.legend(loc=3, fontsize=FS-0.5, **legkwargs)
    
    ### Plot ODFs
    
    if 1:
        ax1 = fig.add_subplot(gs[0,1], projection=prj)
        ax2 = fig.add_subplot(gs[0,2], projection=prj)
        kw = dict(latres=20, lonres=2*20, lvlset=[np.linspace(0,1,9), lambda x,p:'%.1f'%x], cbfraction=0.06)
        kwt = dict(fontsize=FS+1, pad=10)    
        ax1.set_title(r'LROT + REG', **kwt)
        sfplt.plotODF(nlm_reg[tt,:], lm, ax=ax1, **kw)
        ax2.set_title(r'LROT', **kwt)    
        sfplt.plotODF(nlm_noreg[tt,:], lm, ax=ax2, **kw)
        for axi in (ax1,ax2):
            axi.set_global()
            sfplt.plotcoordaxes(axi, geo, fontsize=FS, axislabels='xi')


FuncAnimation(fig, frame, frames=Nt+1).save(\
    "regularization-animation.gif", writer="pillow", fps=int(Nt/3.1), \
    progress_callback=lambda i, n: print(f"\rMaking frame {i+1} of {n}", end=""))
print('')
