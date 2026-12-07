# N. M. Rathmann <rathmann@nbi.ku.dk>, 2022-

import copy, sys, code # code.interact(local=locals())
import numpy as np

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import cartopy.crs as ccrs

sys.path.insert(0, '..')
from localheader import *
from experiments import * # experiment definitions (data structures for experiment files, etc.)

from specfabpy.integrate import lagrangianparcel
from specfabpy import constants as sfconst, state, plotting as sfplt
FS = sfplt.setfont_tex(fontsize=12)
FSLEG = FS-1

#--------------------
# Model integratation
#--------------------

### specfab runs
Nt = 150
L = 20
lm, nlm_len = state.get_lm(L)

DK_uc, tar_uc = dict(type='ps', axis=2, tau=+1, q=0), -0.95
DK_ue, tar_ue = dict(type='ps', axis=2, tau=-1, q=0), 5

kwargs   = dict(Nt=Nt, nu_mul=1, Gamma0=None, Lambda0=None)
kwargs_D = dict(Nt=Nt, nu_mul=1, Gamma0=None, Lambda0=2.5e-2)

iota = -1 # model slip plane directions
nlm_uc1,  sf_F_uc1,  *_ = lagrangianparcel(DK_uc, tar_uc, L, iota=iota, **kwargs) 
nlm_ue1,  sf_F_ue1,  *_ = lagrangianparcel(DK_ue, tar_ue, L, iota=iota, **kwargs) 
nlmd_uc1, sfd_F_uc1, *_ = lagrangianparcel(DK_uc, tar_uc, L, iota=iota, **kwargs_D)
nlmd_ue1, sfd_F_ue1, *_ = lagrangianparcel(DK_ue, tar_ue, L, iota=iota, **kwargs_D) 

iota = +1 # model slip plane normals
nlm_uc2,  sf_F_uc2,  *_ = lagrangianparcel(DK_uc, tar_uc, L, iota=iota, **kwargs) 
nlm_ue2,  sf_F_ue2,  *_ = lagrangianparcel(DK_ue, tar_ue, L, iota=iota, **kwargs) 
nlmd_uc2, sfd_F_uc2, *_ = lagrangianparcel(DK_uc, tar_uc, L, iota=iota, **kwargs_D)
nlmd_ue2, sfd_F_ue2, *_ = lagrangianparcel(DK_ue, tar_ue, L, iota=iota, **kwargs_D) 

### Load D-Rex runs
drex_nlm_ue1, drex_F_ue1 = load_drex_run('axisymmetricExtension',   1)
drex_nlm_ue2, drex_F_ue2 = load_drex_run('axisymmetricExtension',   2)
drex_nlm_uc1, drex_F_uc1 = load_drex_run('axisymmetricCompression', 1)
drex_nlm_uc2, drex_F_uc2 = load_drex_run('axisymmetricCompression', 2)

#--------------------
# Plot
#--------------------

### Setup plot

size = 1.6
fig = plt.figure(figsize=(4*size,1.3*size))
ax = plt.subplot()
plt.subplots_adjust(left=0.08, right=1-0.01, top=0.95, bottom=0.26)

xlims = [-1, 2]
ylims = [0.75, 5]

dx, y0 = 0.035, ylims[-1]*0.42 # *0.55
c='0.0'
x0 = 0
ax.plot([x0,x0], [0,10], ':', lw=1.1, c=c)
ax.text(1*(x0-dx), y0, r'$\uparrow$ {Compression}', color=c, rotation=90, horizontalalignment='right', verticalalignment='bottom', fontsize=FSLEG)
ax.text(1*(x0+dx), y0, r'$\downarrow$ {Extension}', color=c, rotation=90, horizontalalignment='left',  verticalalignment='bottom', fontsize=FSLEG)

### Model lines

lw = 1.75
color_b = sfplt.c_red
color_n = sfplt.c_blue 

Lmax = 6

ax.plot(f_strainzz(sf_F_uc1), state.pfJ_arr(nlm_uc1, Lmax), '-', c=color_b, lw=lw, label=r'SDM') 
ax.plot(f_strainzz(sf_F_ue1), state.pfJ_arr(nlm_ue1, Lmax), '-', c=color_b, lw=lw) 
ax.plot(f_strainzz(sf_F_uc2), state.pfJ_arr(nlm_uc2, Lmax), '-', c=color_n, lw=lw)
ax.plot(f_strainzz(sf_F_ue2), state.pfJ_arr(nlm_ue2, Lmax), '-', c=color_n, lw=lw) 

ax.plot(f_strainzz(sfd_F_uc1), state.pfJ_arr(nlmd_uc1, Lmax), '--', c=color_b, lw=lw, label=r'SDM + $\mathcal{D}$') 
ax.plot(f_strainzz(sfd_F_ue1), state.pfJ_arr(nlmd_ue1, Lmax), '--', c=color_b, lw=lw) 
ax.plot(f_strainzz(sfd_F_uc2), state.pfJ_arr(nlmd_uc2, Lmax), '--', c=color_n, lw=lw)
ax.plot(f_strainzz(sfd_F_ue2), state.pfJ_arr(nlmd_ue2, Lmax), '--', c=color_n, lw=lw) 

ax.plot(f_strainzz(drex_F_uc1), state.pfJ_arr(drex_nlm_uc1, Lmax), ':', color=color_b, lw=lw, label=r'D-Rex')
ax.plot(f_strainzz(drex_F_ue1), state.pfJ_arr(drex_nlm_ue1, Lmax), ':', color=color_b, lw=lw)
ax.plot(f_strainzz(drex_F_uc2), state.pfJ_arr(drex_nlm_uc2, Lmax), ':', color=color_n, lw=lw)
ax.plot(f_strainzz(drex_F_ue2), state.pfJ_arr(drex_nlm_ue2, Lmax), ':', color=color_n, lw=lw)

### Experimental data points

#experiments = (expr_Yabe2020, expr_Boneh2014, expr_Miyazaki2013_uc, expr_Miyazaki2013_ue)
#experiments = (expr_Yabe2020,expr_Miyazaki2013_uc,expr_Miyazaki2013_ue,expr_Boneh2014)
#experiments = (expr_Boneh2014,)    
experiments = (expr_Boneh2014, expr_Yabe2020, expr_Miyazaki2013_uc, expr_Miyazaki2013_ue)
annotatelist = [1,0,0,0]

#mrk = ['s','o','o','^']
mrk = ['d','s','o','o']
#mrk = ['d',]
color_dn = '#2166ac'
color_db = '#b2182b'
color_ln = '#92c5de'
color_lb = '#f4a582'

ms = 8.0
mew = 1.4 # marker edge width

for axname in ['b', 'n']:
    for jj,expr in enumerate(experiments):

        corr = load_olivine_experiment(expr, hatnorm=False)
        x = np.array(corr['%s20'%(axname)])
        y = np.array(corr['%s40'%(axname)])
        z = np.array(corr['%s60'%(axname)])

        Lmax = 6
        nlm = np.zeros((len(x),sfconst.nlm_lenvec[Lmax]), dtype=np.complex64)
        for ii in range(len(x)):
            nlm[ii,:] = state.nlm_iso(Lmax)
            nlm[ii,sfconst.IL0[[2,4,6]]] = [x[ii],y[ii],z[ii]]
        J = state.pfJ_arr(nlm, Lmax)
        X = np.array(expr['Fzz'])
        
        strainzz = X-1
        lbl = expr['plotname'] if axname=='n' else None #'%s ($%s$)'%(expr['plotname'], axname)
        if expr['path'] == 'Miyazaki_etal_2013__UE': lbl = None # don't show Miyazaki_etal_2013 twice in legend
        c = color_dn if (axname=='n') else color_db
        fs = 'full' if annotatelist[jj] else 'none'
        h_, = ax.plot(strainzz, J, ms=ms, markeredgewidth=mew, ls='none', color=c, fillstyle=fs, marker=mrk[jj], label=lbl, zorder=1+(len(experiments)-jj))

box = ax.get_position()
ax.set_position([box.x0, box.y0, box.width * 0.65, box.height])

legkwargs = {'handlelength':1.4, 'framealpha':1.0, 'fancybox':False, 'handletextpad':0.6, 'borderpad':0.37, 'edgecolor':'k'}
leg = ax.legend(fontsize=FSLEG, ncol=1, frameon=False, loc='center left', bbox_to_anchor=(1, 0.5), **legkwargs)
 
[lgd.set_color('black') for lgd in leg.legendHandles]
        
legkwargs = {'handlelength':1.4, 'framealpha':0, 'fancybox':False, 'handletextpad':0.6, 'edgecolor':'k', 'fontsize':FS+1}
h1, = ax.plot([-3,-2], [0,1], '-', color=color_b)
h2, = ax.plot([-3,-2], [0,1], '-', color=color_n) 
hleg = ax.legend([h1,h2], ['$b$', '$n$'], ncol=1, loc=2, bbox_to_anchor=(0.4,1.03), labelspacing=0.15, **legkwargs)

ax.add_artist(leg)
        
### DEBUG 
if 0:
    if 1:
        nlm =  nlm_ue2
        F   = sf_F_ue2
    else:
        nlm =  nlmd_ue2
        F   = sfd_F_ue2
    W = 0.3
    y0 = -0.05
    positions = [
        [0.55, y0, W,W],
        [0.7, y0, W,W],
        [0.85, y0, W,W],]
    geo, prj = sfplt.getprojection(rotation=45, inclination=50)
    for i, pos in enumerate(positions):
        axin = plt.axes(pos, projection=prj) #, transform=ax.transData)
        axin.set_global()
        I = int(len(nlm)/3 * i)
        sfplt.plotODF(nlm[I], lm, axin, lvlset=[np.linspace(0, 0.6, 8), lambda x,p:'%.1f'%x], \
            cblabel='%.1f'%f_strainzz(F)[I], cmap='Spectral', showcb=True, nchunk=50)
        
### Ticks, limits, etc.

ax.set_xticks(np.arange(-1,15,1))
ax.set_xticks(np.arange(-1,15,0.5), minor=True)
ax.set_yticks(np.arange(1,20,1))
ax.set_yticks(np.arange(1,20,1), minor=True)
ax.set_xlim(xlims)
ax.set_ylim(ylims)

ax.set_ylabel(r'$J$')
ax.set_xlabel(r'$\epsilon_{zz}$')
ax.xaxis.set_label_coords(.58, -0.17)

### Parcel deformation examples

F_uc = sf_F_uc1[np.argmin(np.abs(sf_F_uc1[:,2,2] - 0.5)),:,:]
F_ue = sf_F_ue1[np.argmin(np.abs(sf_F_ue1[:,2,2] - 1.5)),:,:]

W = 0.24
ax1 = plt.axes([0.05, 0.02, W,W], projection='3d')
ax1.patch.set_visible(False)
ax2 = plt.axes([0.25, -0.01, W,W], projection='3d')
ax2.patch.set_visible(False)

kwargs = dict(azim=35, axscale=1, axislabels=True, drawinit=True, fonttex=True, lw=0.75, colorinit=sfplt.c_dred)
sfplt.plotparcel(ax1, F_uc, **kwargs)
sfplt.plotparcel(ax2, F_ue, **kwargs)

### Save fig

plt.savefig('J-index-validation.pdf', dpi=300, bbox_inches='tight', pad_inches=0.1)

