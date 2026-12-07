# N. M. Rathmann <rathmann@nbi.ku.dk>, 2023-

import sys, os, copy, code # code.interact(local=locals())
import numpy as np

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.colors
import cmasher as cmr

sys.path.insert(0, '..')
from localheader import *

from specfabpy import constants as sfconst, state, utils, plotting as sfplt
FS = sfplt.setfont_tex(fontsize=12)

#--------------------
# Config
#--------------------

L = 8
lm, nlm_len = state.get_lm(L) 

xlims, ylims = [-1.42, 2.45], [-1.4,3.5]
RESX = RESY = 5*100
sp = utils.StateSpace(xlims, ylims, RESX, RESY)
norm = sfconst.snorm

#--------------------
# Construct plot
#--------------------

### Setup figure

scale = 3.75
fig = plt.figure(figsize=(1.2*scale,0.9*scale))
plt.subplots_adjust(left=0.12, right=0.99, top=0.98, bottom=0.15)
ax = plt.gca()
sc = np.diff(ylims)/np.diff(xlims)

sp.setup_axis(ax, fontsize=FS+1)
sp.plot_mask(ax)
sp.plot_endmembers(ax, FS, ms=8.5, dy0=0.07, show_circle=False, isolbl_above=False, c_planar=sp.c_planar, c_pole=sp.c_pole)

### Plot ideal CPOs

c_top = "k"
c_bot = "#762a83"
ax.plot(sp.x_top, sp.y_top,  ':', c=c_top, zorder=10, label=r'Planar--Pole linear combination')
ax.plot(sp.x_bot, sp.y_bot, '--', c=c_bot, zorder=10, label=r'$n_l^0 = Y_l^0(\theta,0)$')

### Misc

plt.text(2.25, -0.75, '{\\bf Unphysical}\n\\bf{eigenvalues}', color='0.3', ha='center', rotation=90, fontsize=FS-1)
legkwargs = {'handlelength':1.4, 'framealpha':1.0, 'fancybox':False, 'columnspacing': 0.5, 'handletextpad':0.4, 'borderpad':0.37, 'edgecolor':'k'}
leg = plt.legend(loc=2, fontsize=FS, frameon=False, ncol=1, **legkwargs); 

### Plot ODF insets?

if 1:

    geo, prj = sfplt.getprojection(rotation=55+180, inclination=50)

    arr = lambda ang: 0.11*np.array([np.cos(np.deg2rad(ang)),np.sin(np.deg2rad(ang))])
    n00 = norm
    N = len(sp.colat)
    I = [0, int(N/4*1.15), int(N/2), -1]
    lvlmax = 1.0
    lvlmin = 0.2
    title = lambda Ii: r'$\theta=\SI{%i}{\degree}$'%(np.rad2deg(sp.colat[Ii]))
    ODF_plots = (\
        {'nlm':sp.nlmhat_bot[I[3]], 'title':title(I[3]), 'c':'none', 'axloc':(0.105, 0.25), 'darr':arr(-90), 'lvlmax':lvlmax, 'lvlmin':lvlmin}, \
        {'nlm':sp.nlmhat_bot[I[2]], 'title':title(I[2]), 'c':c_bot,  'axloc':(0.49, 0.30), 'darr':arr(+90), 'lvlmax':lvlmax, 'lvlmin':lvlmin}, \
        {'nlm':sp.nlmhat_bot[I[1]], 'title':title(I[1]), 'c':c_bot,  'axloc':(0.72, 0.18), 'darr':arr(-90), 'lvlmax':lvlmax, 'lvlmin':lvlmin}, \
        {'nlm':sp.nlmhat_bot[I[0]], 'title':title(I[0]), 'c':'none', 'axloc':(0.86, 0.56), 'darr':arr(-90), 'lvlmax':lvlmax, 'lvlmin':lvlmin*1.8}, \
        {'nlm':sp.nlmhat_top[15],   'title':r'15/85\%',  'c':c_top,  'axloc':(0.35, 0.43), 'darr':arr(-45), 'lvlmax':lvlmax, 'lvlmin':lvlmin}, \
        {'nlm':sp.nlmhat_top[45],   'title':r'45/55\%',  'c':c_top,  'axloc':(0.57, 0.52), 'darr':arr(-45), 'lvlmax':lvlmax, 'lvlmin':lvlmin}, \
    )

    for ODF in ODF_plots:

        W = 0.165 # ax width
        axpos = [ODF['axloc'][0],ODF['axloc'][1], W,W]
        axin = plt.axes(axpos, projection=prj) #, transform=ax.transData)
        axin.set_global()
        
        nlm = ODF['nlm']
        cmap = cmr.get_sub_cmap('Greys', 0.25, 1) # don't include pure white.
        cmap.set_under('w')
        lvlset = [np.linspace(ODF['lvlmin'], ODF['lvlmax'], 8), lambda x,p:'%.1f'%x]
        sfplt.plotODF(nlm*norm, lm, axin, lvlset=lvlset, cmap=cmap, showcb=False)

        # Arrow to ODF state
        n20, n40 = np.real(nlm[sfconst.I20]), np.real(nlm[sfconst.I40])
        ax.annotate("", xy=(n20, n40), xycoords='data', \
                        xytext=(n20+ODF['darr'][0]/norm, n40+sc**2*ODF['darr'][1]/norm), textcoords='data', \
                        arrowprops=dict(arrowstyle="-|>", connectionstyle="arc3", linewidth=1.5, edgecolor='0.2', facecolor='0.2'),zorder=20)            

        ax.plot(n20, n40, 's', c=ODF['c'], fillstyle='full', ms=7.0)

        axin.set_title(ODF['title'], fontsize=FS, pad=4)

### Save figure

plt.savefig('state-space-ideal.png', dpi=175, bbox_inches='tight', pad_inches=0.1)

