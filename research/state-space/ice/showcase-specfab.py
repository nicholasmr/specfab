# N. M. Rathmann <rathmann@nbi.ku.dk>, 2023-

import sys, os, copy, code # code.interact(local=locals())
import numpy as np

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.colors
from matplotlib.animation import FuncAnimation
from PIL import Image
import cmasher as cmr

sys.path.insert(0, '..')
from localheader import *
from experiments import * # experiment definitions (data structures for experiment files, etc.)

from specfabpy import utils, state, constants, kinematics, plotting as sfplt
from specfabpy.utils import StateSpace
from specfabpy.integrate import lagrangianparcel

FS = sfplt.setfont_tex(fontsize=12, texfont='pazo')

#--------------------
# SETUP
#--------------------

DEBUG = 0 # Low-resolution plotting, etc.

if DEBUG: 
    Nt = 4
    RESX = RESY = 4*50 
else:
    Nt = 100
    RESX = RESY = 5*100

Nt_uc = Nt_ue = Nt
Nt_dx = int(Nt*0.9)
Nt_tot = Nt_uc + Nt_ue + Nt_dx

L = 20
lm, nlm_len = state.get_lm(L) 

xlims = [-1.42, 2.45]
ylims = [-1.7, 3.5]

sp = StateSpace(xlims, ylims, RESX, RESY)

#--------------------
# OBSERVATIONS
#--------------------

experiments = (expr_LAWDOME, expr_GRIP) 

experiments[0]['plotname'] = 'Law Dome'
experiments[0]['color'] = '#fc8d62'

experiments[1]['plotname'] = 'GRIP'
experiments[1]['color'] = '#66c2a5'

#--------------------
# STATE TRAJECTORY
#--------------------

strain_target_uc = -0.85
strain_target_ue = +1.8
args_uc = (dict(type='pureshear', axis=2, tau=+1, q=0), strain_target_uc, L)
args_ue = (dict(type='pureshear', axis=2, tau=-1, q=0), strain_target_ue, L)
nlm_uc, F_uc, time_uc, ugrad_uc = lagrangianparcel(*args_uc, Nt=Nt_uc, iota=+1, nu_mul=1)
nlm_ue, F_ue, time_ue, ugrad_ue = lagrangianparcel(*args_ue, Nt=Nt_ue, iota=+1, nu_mul=1)
nlm_dx, F_dx, time_dx, ugrad_dx = lagrangianparcel(*args_uc, Nt=Nt_dx, iota=0, nu_mul=1.1, Gamma0=3)
nlm_uc /= constants.snorm # nlm is now normalized (nhat coefs)
nlm_ue /= constants.snorm
nlm_dx /= constants.snorm
#strainzz_uc = np.array([kinematics.F_to_strain(F_ue[tt,:,:])[2,2] for tt in range(Nt+1)])
#strainzz_ue = np.array([kinematics.F_to_strain(F_uc[tt,:,:])[2,2] for tt in range(Nt+1)])
#strainzz_dx = strainzz_uc

#--------------------
# PLOT
#--------------------

scale = 5
fig = plt.figure(figsize=(0.9*scale,0.7*scale))
PAD = 0.17
W, H = fig.get_size_inches()
plt.subplots_adjust(left=4*PAD/W, right=1-1*PAD/W, bottom=3.7*PAD/H, top=1-1*PAD/H)

def frame(tt):

    fig.clf()
    ax = plt.gca()
    
    ### Select state 

    if tt <= Nt_uc:
        nlm = nlm_uc
        F = F_uc
        lvls = np.linspace(0.1,0.9,6)
    elif tt <= Nt_uc+Nt_ue:
        tt -= Nt_uc
        nlm = nlm_ue
        F = F_ue
        lvls = np.linspace(0.05,0.5,6)
    else:
        tt -= Nt_uc+Nt_ue
        nlm = nlm_dx
        F = F_dx
        lvls = np.linspace(0.05,0.5,6)
    
    ### Plot setup

    sp.setup_axis(ax, fontsize=FS+1)
    sp.plot_mask(ax)
    sp.plot_endmembers(ax, FS, isolbl_above=False)
    sp.plot_E_CAFFE(ax)

    ### Plot model trajectories

    sp.plot_trajectory(ax, nlm[:tt])
    
    ### Plot observations 
    
    mrk = ['s','o','d']
    ss = [4,1,1] # sub-sample interval
    for ii,expr in enumerate(experiments):
        _, nl0, fnames = load_ice_experiment(expr, use_rotated=True)
        x, y = nl0[0], nl0[1]
        ax.plot(x[::ss[ii]], y[::ss[ii]], ms=8, ls='none', color=expr['color'], fillstyle='none', marker=mrk[ii], label=expr['plotname'])

    ### Misc
    
    legkwargs = {'handlelength':1.1, 'framealpha':1.0, 'fancybox':False, 'columnspacing': 0.5, 'handletextpad':0.4, 'borderpad':0.37, 'edgecolor':'k'}
    leg = plt.legend(loc=2, fontsize=FS-1, frameon=False, ncol=1, **legkwargs); 

    ### Plot ODF inset
    
    if 1:
        W = 0.25 # ax width
        axpos = [0.725, 0.215, W,W]
        geo, prj = sfplt.getprojection(rotation=50+180, inclination=50)   
        axin = plt.axes(axpos, projection=prj) #, transform=ax.transData)
        axin.set_global()
        sfplt.plotODF(nlm[tt,:], lm, axin, lvlset=[lvls, lambda x,p:'%.1f'%x], showcb=False, latres=20, lonres=2*20)
        axin.set_title(r'{\bf ODF}', fontsize=FS)

    ### Plot parcel

    if 1:
        W = 0.18 # ax width
        axpos = [0.145,0.185, W,W]
        ax_sub = plt.axes(axpos, projection='3d')
        ax_sub.patch.set_alpha(0.0)
        lw = 0.9
        sfplt.plotparcel(ax_sub, F[tt,:,:], lw=lw, lwinit=lw, drawinit=False, axislabels=False, facecolor='0.3', alphamul=2, fonttex=False)

    ### Logo 
    
    W = 0.20
    ax_img = fig.add_axes([0.455, 0.78, W,W])
    ax_img.imshow(Image.open("../../../images/logo/logo.png"))
    ax_img.axis("off")


if 1:
    FuncAnimation(fig, frame, frames=Nt_tot).save(\
        "showcase-specfab.gif", writer="pillow", fps=int(Nt/3), dpi=125,  \
        progress_callback=lambda i, n: print(f"\rMaking frame {i+1} of {n}", end=""))
    print('')
else:
    tt = int(Nt_tot/1)
    frame(tt)
    plt.savefig('showcase-specfab-%i'%(tt), dpi=125)
    
