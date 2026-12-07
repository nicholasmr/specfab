import numpy as np
from scipy.spatial.transform import Rotation as R
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from specfabpy import utils, constants, state
from specfabpy import plotting as sfplt

L = 8 # spectral truncation
lm, nlm_len = state.get_lm(L) 

def plot(a2, fname):

    nlm = state.a2_to_nlm(a2)
    nlm_rot = state.rotate_nlm_xz2xy(nlm)
    
    fig = plt.figure(figsize=(5,2))
    gs = gridspec.GridSpec(1,3)
    geoxz, prjxz = sfplt.getprojection(rotation=-90, inclination=90)
    geoxy, prjxy = sfplt.getprojection(rotation=-90, inclination=0)
    ax1 = plt.subplot(gs[0,0], projection=prjxz)
    ax2 = plt.subplot(gs[0,1], projection=prjxz)
    ax3 = plt.subplot(gs[0,2], projection=prjxy)
    axi = (ax1,ax2,ax3)
    for ax in axi: ax.set_global()
        
    kwargs = dict(lvlset=(np.linspace(0.0, 0.3, 8), lambda x,p:'%.1f'%x), showcb=False)
    sfplt.plotODF(nlm,     lm, ax1, **kwargs)
    sfplt.plotODF(nlm_rot, lm, ax2, **kwargs)
    sfplt.plotODF(nlm_rot, lm, ax3, **kwargs)

    ax1.set_title(r'original (xz)')
    ax2.set_title(r'rotated (xz)')
    ax3.set_title(r'rotated (xy)')

    kwargs = dict(axislabels='xi')
    sfplt.plotcoordaxes(ax1, geoxz, **kwargs)
    sfplt.plotcoordaxes(ax2, geoxz, **kwargs)
    sfplt.plotcoordaxes(ax3, geoxy, **kwargs)
        
    plt.tight_layout()
    plt.savefig('rotate-xz2xy-%s.png'%(fname), dpi=150, pad_inches=0.1, bbox_inches='tight')

"""
Plot
"""    

x,y,z = np.eye(3)

a2_gdl = np.diag([0.0,0.5,0.5])
M = R.from_rotvec(np.deg2rad(20) * y).as_matrix()
a2 = np.matmul(M.T, np.matmul(a2_gdl, M))
plot(a2, 'girdle')

a2_pol = np.diag([0.0,0.2,0.8])
M = R.from_rotvec(np.deg2rad(20) * y).as_matrix()
a2 = np.matmul(M.T, np.matmul(a2_pol, M))
plot(a2, 'pole')
