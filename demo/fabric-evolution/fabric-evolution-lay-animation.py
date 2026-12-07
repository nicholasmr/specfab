# N. M. Rathmann <rathmann@nbi.ku.dk>, 2025-

import sys, os, copy, code # code.interact(local=locals())
import numpy as np

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.animation import FuncAnimation
from PIL import Image

from specfabpy import state
from specfabpy.integrate import lagrangianparcel
from specfabpy import plotting as sfplt

FS = sfplt.setfont_tex(fontsize=11, texfont='pazo')

#---------------------
# FABRIC EVOLUTION
#---------------------

Nt = 100
#Nt = 10 # debug

L = 10
lm, nlm_len = state.get_lm(L) 

DK = dict(type='ps', q=0,  axis=2)
args = (DK, -0.95, L) # DK, strain_target, L
nlm_LROT, *_ = lagrangianparcel(*args, Nt=Nt, nlm0=None, iota=1, nu_mul=1, Gamma0=None)
nlm_DDRX, *_ = lagrangianparcel(*args, Nt=Nt, nlm0=None, iota=1, nu_mul=1, Gamma0=1e1)

### Plot

scale = 1.5
fig = plt.figure(figsize=(2*scale,1*scale))
gs = fig.add_gridspec(1,2)
PAD = 0.1
W, H = fig.get_size_inches()
gs.update(wspace=0.4, left=0.6*PAD/W, right=1-1.5*PAD/W, bottom=0.6*PAD/H, top=1-3.5*PAD/H)
geo, prj = sfplt.getprojection(rotation=50-90, inclination=50)

######

nlm_list = [nlm_LROT, nlm_DDRX]

def frame(tt):

    fig.clf()
    axi = [fig.add_subplot(gs[0,jj], projection=prj) for jj in range(2)]
    
    for jj in range(2): 
        axi[jj].set_global(); 
        sfplt.plotODF(nlm_list[jj][tt], lm, axi[jj], lvlset=[np.linspace(0, 0.8 if jj==0 else 0.5, 9), lambda x,p:'%.1f'%x], \
            showcb=False, latres=25, lonres=2*25)
        sfplt.plotcoordaxes(axi[jj], geo, axislabels='xi')
    
    axi[0].set_title(r'no DDRX', fontsize=FS, pad=10)
    axi[1].set_title(r'with DDRX', fontsize=FS, pad=10)
    
    coords = (0.65, 0.1, 0.3)
    img_ax = fig.add_axes([0.35, *coords])
    img_ax.imshow(Image.open("temp-cold.png"))
    img_ax.axis("off")
    img_ax = fig.add_axes([0.90, *coords])
    img_ax.imshow(Image.open("temp-warm.png"))
    img_ax.axis("off")

FuncAnimation(fig, frame, frames=Nt+1).save(\
    "fabric-evolution-lay.gif", writer="pillow", fps=int(Nt/3), dpi=175, \
    progress_callback=lambda i, n: print(f"\rMaking frame {i+1} of {n}", end=""))
print('')

