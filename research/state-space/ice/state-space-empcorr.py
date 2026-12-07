# N. M. Rathmann <rathmann@nbi.ku.dk>, 2023-

import sys, os, copy, code # code.interact(local=locals())
import numpy as np

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.colors

sys.path.insert(0, '..')
from localheader import *
from experiments import * # experiment definitions (data structures for experiment files, etc.)

from specfabpy import constants as sfconst, state, utils, plotting as sfplt
FS = sfplt.setfont_tex(fontsize=12)

#--------------------
# Config
#--------------------

experiments = (expr_GRIP, expr_LAWDOME,  expr_EGRIP_MAIN, expr_SPICE, expr_Priestley, expr_EGRIP_S5) 

L = 8
lm, nlm_len = state.get_lm(L) 

xlims, ylims = [-1.42, 2.45], [-1.4,3.5]
RESX = RESY = 5*100
sp = utils.StateSpace(xlims, ylims, RESX, RESY)
norm = sfconst.snorm

#--------------------
# Construct plot
#--------------------

scale = 3.5
fig = plt.figure(figsize=(1.3*scale,1.1*scale))
plt.subplots_adjust(left=0.12, right=0.99, top=0.88, bottom=0.13)
ax = plt.gca()
sc = np.diff(ylims)/np.diff(xlims)

sp.setup_axis(ax, fontsize=FS+1)
sp.setup_secondary_xaxis(ax, fontsize=FS+1)

### Mask and end-members

sp.set_mask_shading(shade_circle=False) 
sp.plot_mask(ax)
sp.plot_endmembers(ax, FS, ms=8.5, dy0=0.07, show_circle=False, c_planar=sp.c_planar, c_pole=sp.c_pole)
plt.text(2.0, -1.1, '{\\bf Unphysical}\n\\bf{eigenvalues}', color=sp.c_dgray, ha='center', rotation=0, fontsize=FS-1)

### Experimental data points

for ii,expr in enumerate(experiments):
    corr = load_ice_experiment(expr)
    x, y = corr['n20'], corr['n40']
    if expr['type']=='ss':  mrk = 's'
    if expr['type']=='ue':  mrk = '^'
    if expr['type']=='uc':  mrk = 'd'
    if expr['type']=='ucw': mrk = 'X'
    ax.plot(x, y, ms=8, ls='none', color=expr['color'], fillstyle='none', marker=mrk, label=expr['plotname'], zorder=1+(len(experiments)-ii))

### Correlation lines

ax.plot(sp.x, sp.y_empcorr, '-k', lw=2, label='Empirical correlation', zorder=10)
ax.plot(sp.x, sp.y_IBOF, ':k', lw=2, label='IBOF closure', zorder=10)

### Misc

legkwargs = {'handlelength':1.4, 'framealpha':1.0, 'fancybox':False, 'columnspacing': 0.5, 'handletextpad':0.4, 'borderpad':0.37, 'edgecolor':'k'}
leg = plt.legend(loc=2, fontsize=FS, frameon=False, ncol=2, **legkwargs); 

### Plot ODF insets?

if 1:

    geo, prj = sfplt.getprojection(rotation=55+180, inclination=50)

    ### Modeled data
    
    arr = lambda ang: 0.125*np.array([np.cos(np.deg2rad(ang)),np.sin(np.deg2rad(ang))])
    n00 = norm
    nlm_constructor = lambda nhat20: np.array([n00, 0,0,nhat20*n00,0,0, 0,0,0,0,state.nhat40_empcorr_ice(nhat20)[0]*n00,0,0,0,0], dtype=np.complex128)
    ODF_plots = (\
        {'nlm':nlm_constructor(-0.75), 'axloc':(0.202, 0.145), 'darr':arr(-90), 'lvlmax':0.4}, \
        {'nlm':nlm_constructor(+1.00), 'axloc':(0.60, 0.155), 'darr':arr(-90), 'lvlmax':0.4}, \
        {'nlm':nlm_constructor(+1.75), 'axloc':(0.77, 0.315), 'darr':arr(-90), 'lvlmax':0.4}, \
    )

    for ODF in ODF_plots:

        W = 0.135 # ax width
        axpos = [ODF['axloc'][0],ODF['axloc'][1], W,W]
        axin = plt.axes(axpos, projection=prj) #, transform=ax.transData)
        axin.set_global()
        
        nlm = ODF['nlm']
        lvlset = [np.linspace(0.0,ODF['lvlmax'],6), lambda x,p:'%.1f'%x]
        sfplt.plotODF(nlm, lm, axin, lvlset=lvlset, showcb=False)

        # Arrow to ODF state
        n20, n40 = np.real(nlm[sfconst.I20])/norm, np.real(nlm[sfconst.I40])/norm
        ax.annotate("", xy=(n20, n40), xycoords='data', \
                        xytext=(n20+ODF['darr'][0]/norm, n40+sc**2*ODF['darr'][1]/norm), textcoords='data', \
                        arrowprops=dict(arrowstyle="-|>", connectionstyle="arc3", linewidth=1.5, edgecolor='0.2', facecolor='0.2'),zorder=20)            

plt.savefig('state-space-empcorr.png', dpi=175, bbox_inches='tight', pad_inches=0.1)

