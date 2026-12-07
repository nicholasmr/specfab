# N. M. Rathmann <rathmann@nbi.ku.dk>, 2025-

# Plot gradient flow models of LROT and DDRX

import numpy as np
import code # code.interact(local=locals())
import matplotlib.pyplot as plt
from specfabpy import irrep, constants
from specfabpy import plotting as sfplt
FS = sfplt.setfont_tex(fontsize=11, texfont='pazo')

### Setup

ugrad_uc = np.diag([1/2,1/2,-1.])
ugrad_cc = np.diag([0,1,-1.])
ugrad_ss = np.einsum('i,j',[0,1.,0],[0,0,1]) # y-z shear 

def make_fig(scale=0.9, hspace=0.6):

    fig = plt.figure(figsize=(4*scale,3.5*scale))
    gs = fig.add_gridspec(2,3)
    dlr = 0.01
    gs.update(left=dlr, right=1-dlr, top=0.975, bottom=0.2, wspace=0.8, hspace=hspace)

    #geo, prj = sfplt.getprojection(rotation=55-90, inclination=50) 
    geo, prj = sfplt.getprojection(rotation=40-90, inclination=50) # old: 50+180

    axU = [fig.add_subplot(gs[0,ii], projection=prj) for ii in range(3)]
    axv = [fig.add_subplot(gs[1,ii], projection=prj) for ii in range(3)]
    for ax in axU+axv: ax.set_global()
    return axU,axv, fig, geo

kw_plotres = dict(latres=50, lonres=2*50)
kw_coordax = dict(axislabels='vuxi', color='k')
kw_savefig = dict(transparent=False, dpi=250, bbox_inches='tight', pad_inches=0.02)

kw_pot_cf = dict(levels=None, cmap='Greys', nchunk=None, extend='both')
kw_pot_cb = dict(ticks=None, fraction=0.075, aspect=9, pad=0.1, orientation='horizontal')
kw_cdot   = dict(lvls=np.arange(0, 0.8+0.01, 0.2), cmap='YlOrBr', cbaspect=kw_pot_cb['aspect'], nchunk=None, arrscale=5)

### LROT GRADIENT FLOW

def plot_LROT(axU, axv, ugrad):

    D, W = irrep.sympart(ugrad), irrep.skewpart(ugrad)
    ulm = irrep.potential_SROT(D)
    hlm = irrep.potential_CROT(W)
    
    # Potential
    lvls = np.arange(-0.4, 0.4+0.01, 0.2)
    kw_pot_cf['levels'] = lvls
    kw_pot_cb['ticks']  = lvls[::2]
    #
    ulm_normalized = irrep.potential_SROT(D/np.linalg.norm(D))
    U = sfplt.discretize(ulm_normalized, constants.lm, **kw_plotres)
    hU, hcb = sfplt.plotS2field(axU, *U, kwargs_cf=kw_pot_cf, kwargs_cb=kw_pot_cb)
    hcb.set_label(r'$U/\norm{\vb*{\dot{\epsilon}}}$', labelpad=None)
    hcb.ax.xaxis.set_ticks(lvls, minor=True)
    sfplt.plotcoordaxes(axU, geo, **kw_coordax)
    
    # c-axis velocity
    sfplt.plotcdot(axv, ulm, hlm, cblabel=r'$\norm*{\vb{\dot{c}}}/\norm{\grad\vb{v}}$', norm=np.linalg.norm(ugrad), **kw_cdot)
    sfplt.plotcoordaxes(axv, geo, **kw_coordax)
    
if 1:
    axU,axv, fig, geo = make_fig()
    plot_LROT(axU[0], axv[0], ugrad_uc)
    plot_LROT(axU[1], axv[1], ugrad_cc)
    plot_LROT(axU[2], axv[2], ugrad_ss)
    plt.savefig('gradflow-LROT.pdf', **kw_savefig)

### DDRX GRADIENT FLOW

def plot_DDRX(axU, axv, ugrad):

    S = irrep.sympart(ugrad) # assume S (devstress) is coaxial to D (strainrate)
    ulm = irrep.potential_DDRX(S) # normalizes S
    hlm0 = [0]*constants.L1len # dummy
    
    ### Potential
    lvls = np.arange(-5/2, 0.0+0.05, 0.5)
    kw_pot_cf['levels'] = lvls
    kw_pot_cf['extend'] = 'both'
    kw_pot_cb['ticks']  = lvls[1::2]
    #
    U = sfplt.discretize(ulm, constants.lm, **kw_plotres) # deformability (=-U)
    hU, hcb = sfplt.plotS2field(axU, *U, kwargs_cf=kw_pot_cf, kwargs_cb=kw_pot_cb)
    hcb.set_label('$U$', labelpad=None)
    hcb.ax.xaxis.set_ticks(lvls, minor=True)
    sfplt.plotcoordaxes(axU, geo, **kw_coordax)
    
    ### c-axis velocity

    kw_cdot['lvls'] = np.arange(0, 4+0.01, 1)
    kw_cdot['arrscale'] = 25
    sfplt.plotcdot(axv, ulm, hlm0, cblabel=r'$\norm*{\vb{\dot{c}}}/\Gamma$', norm=np.linalg.norm(ugrad), **kw_cdot)
    sfplt.plotcoordaxes(axv, geo, **kw_coordax)
    
if 1:
    axU,axv, fig, geo = make_fig()
    plot_DDRX(axU[0], axv[0], ugrad_uc)
    plot_DDRX(axU[1], axv[1], ugrad_cc)
    plot_DDRX(axU[2], axv[2], ugrad_ss)
    plt.savefig('gradflow-DDRX.pdf', **kw_savefig)

