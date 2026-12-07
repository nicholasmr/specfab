# N. M. Rathmann <rathmann@nbi.ku.dk>, 2025-

# Plot DDRX decay rate

import numpy as np
import code # code.interact(local=locals())
import matplotlib.pyplot as plt
import matplotlib.colors as colors
from specfabpy import constants, irrep, state
from specfabpy import plotting as sfplt
FS = sfplt.setfont_tex(fontsize=11, texfont='pazo')

### Setup 

tau_uc = np.diag([1/2,1/2,-1.])
tau_cc = np.diag([0,1,-1.])
tau_ss = irrep.sympart(np.einsum('i,j',[0,1.,0],[0,0,1])) # y-z shear

def make_fig(scale=0.9, hspace=0.6):

    fig = plt.figure(figsize=(4*scale,3.5*scale))
    gs = fig.add_gridspec(2,3)
    dlr = 0.01
    gs.update(left=dlr, right=1-dlr, top=0.975, bottom=0.2, wspace=0.8, hspace=hspace)

    #geo, prj = sfplt.getprojection(rotation=55-90, inclination=50) 
    geo, prj = sfplt.getprojection(rotation=40-90, inclination=50) # old: 50+180

    axD   = [fig.add_subplot(gs[0,ii], projection=prj) for ii in range(3)]
    axgam = [fig.add_subplot(gs[1,ii], projection=prj) for ii in range(3)]
    for ax in axD+axgam: ax.set_global()
    return axD,axgam, fig, geo

kw_plotres = dict(latres=50, lonres=2*50)
kw_coordax = dict(axislabels='vuxi', color='k')
kw_savefig = dict(transparent=False, dpi=250, bbox_inches='tight', pad_inches=0.02)
kw_cbax    = dict(fraction=0.075, aspect=9, pad=0.1, orientation='horizontal')

def plot_DDRX(axD, axgam, S, L=4):

    nlm = state.nlm_iso(L)
#    nlm = state.nlm_idealz(0, L)
#    nlm = state.nlm_idealz(np.pi/4, L)
    dlm = irrep.deformability(S)
    evD = irrep.ev_deformability(nlm, S)
    
    ### Deformability

    D, lat, lon = sfplt.discretize(dlm, constants.lm, **kw_plotres) # deformability (=-U)
    lvls = np.arange(0, 5/2+0.05, 0.5)
    kw_cf = dict(levels=lvls, cmap='Greys', extend='neither')
    kw_cb = dict(ticks=lvls[::2], **kw_cbax)
    hU, hcb = sfplt.plotS2field(axD, D, lat, lon, kwargs_cf=kw_cf, kwargs_cb=kw_cb)
    hcb.set_label('$D$', labelpad=None)
    hcb.ax.xaxis.set_ticks(lvls, minor=True)
    sfplt.plotcoordaxes(axD, geo, **kw_coordax)
    
    ### Decay rate for isotropic CPO

    lvls = np.arange(-1, 1.5+0.05, 0.5)
    kw_cf = dict(levels=lvls, cmap='RdBu_r', extend='both', norm=colors.CenteredNorm(vcenter=0))
    kw_cb = dict(ticks=lvls[::2], **kw_cbax)
    F = D - evD # Gamma/Gamma_0 (normalized decay rate)
    hU, hcb = sfplt.plotS2field(axgam, F, lat, lon, kwargs_cf=kw_cf, kwargs_cb=kw_cb)
    hcb.set_label('$\Gamma/\Gamma_0$', labelpad=None)
    hcb.ax.xaxis.set_ticks(lvls, minor=True)
    sfplt.plotcoordaxes(axD, geo, **kw_coordax)
    
axD,axgam, fig, geo = make_fig()
plot_DDRX(axD[0], axgam[0], tau_uc)
plot_DDRX(axD[1], axgam[1], tau_cc)
plot_DDRX(axD[2], axgam[2], tau_ss)
plt.savefig('decayrate-DDRX.pdf', **kw_savefig)

