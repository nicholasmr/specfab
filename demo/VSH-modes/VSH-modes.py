# N. M. Rathmann <rathmann@nbi.ku.dk>, 2025-

import numpy as np
import code # code.interact(local=locals())
from specfabpy import constants
from specfabpy import plotting as sfplt
FS = sfplt.setfont_tex(fontsize=12, texfont='pazo')
import matplotlib.pyplot as plt

def make_fig(scale=1.5):
    fig = plt.figure(figsize=(3.4*scale,1.1*scale))
    gs = fig.add_gridspec(1,5)
    dlr = 0.005
    gs.update(left=dlr, right=1-dlr, top=0.975, bottom=0.35, wspace=0.15, hspace=0.0)
    geo, prj = sfplt.getprojection(rotation=55-90, inclination=50) 
    axes = [fig.add_subplot(gs[0,ii], projection=prj) for ii in range(5)]
    for ax in axes: ax.set_global()
    return axes, fig, geo

axes, fig, geo = make_fig()
sfplt.plotQlm(axes[0], 1,0)
sfplt.plotQlm(axes[1], 1,1)
sfplt.plotPlm(axes[2], 2,0)
sfplt.plotPlm(axes[3], 2,1)
sfplt.plotPlm(axes[4], 2,2)
for ax in axes: sfplt.plotcoordaxes(ax, geo, axislabels='vuxi', color='k', fontsize=FS+1)
plt.savefig('VSH-modes-LROT.pdf', transparent=False, dpi=250)

axes, fig, geo = make_fig()
for m in range(0,4+1): sfplt.plotPlm(axes[m], 4,m, lvls=np.arange(0, 2+0.01, 2*0.25), arrscale=14)
for ax in axes: sfplt.plotcoordaxes(ax, geo, axislabels='vuxi', color='k', fontsize=FS+1)
plt.savefig('VSH-modes-DDRX.pdf', transparent=False, dpi=250)
