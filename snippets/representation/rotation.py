import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from specfabpy import state, constants
from specfabpy import plotting as sfplt

L = 8 # spectral truncation
lm, nlm_len = state.get_lm(L) 

"""
Construct arbitrary CPO to rotate
"""

a2 = np.diag([0, 0, 1]) # arbitrary second-order structure tensor
nlm = np.zeros((nlm_len), dtype=np.complex64) # state vector (array of expansion coefficients)
nlm[:constants.L2len] = state.a2_to_nlm(a2) # l<=2 expansion coefficients

"""
Rotate ODF
"""

# Note: assumes L=<12 (rotation for larger L is not implemented)
theta = np.deg2rad(45) 
phi   = np.deg2rad(45)
nlm_rot1 = state.rotate_nlm(nlm, theta, 0)    # first rotate around y axis in xz plane
nlm_rot2 = state.rotate_nlm(nlm_rot1, 0, phi) # next  rotate around z axis in xy plane 
nlm_rot3 = state.rotate_nlm(nlm_rot2, -theta, -phi) # rotate back

"""
Setup axes and projection
"""

scale = 1.3
fig = plt.figure(figsize=(4*scale,1.4*scale))
gs = gridspec.GridSpec(1,4)
a = 0.03
gs.update(left=a, right=1-a, bottom=0.175, wspace=0.1)

geo, prj = sfplt.getprojection(rotation=45, inclination=45)
axi = [plt.subplot(gs[0, ii], projection=prj) for ii in range(4)]
for ax in axi: ax.set_global()

"""
Plot
"""

kw = dict(showcb=False, cblabel='ODF', lvlset=(np.linspace(0,0.6,9), lambda x,p:'%.1f'%x))

sfplt.plotODF(nlm, lm, axi[0], **kw)
sfplt.plotcoordaxes(axi[0], geo, axislabels='xi')
axi[0].set_title(r'nlm')

sfplt.plotODF(nlm_rot1, lm, axi[1], **kw)
sfplt.plotcoordaxes(axi[1], geo, axislabels='xi')
axi[1].set_title(r'nlm_rot1')

sfplt.plotODF(nlm_rot2, lm, axi[2], **kw)
sfplt.plotcoordaxes(axi[2], geo, axislabels='xi')
axi[2].set_title(r'nlm_rot2')

sfplt.plotODF(nlm_rot3, lm, axi[3], **kw)
sfplt.plotcoordaxes(axi[3], geo, axislabels='xi')
axi[3].set_title(r'nlm_rot3')

# Save figure
fout = 'rotation.png'
print('Saving %s'%(fout))
plt.savefig(fout, dpi=150, pad_inches=0.05, bbox_inches='tight')
