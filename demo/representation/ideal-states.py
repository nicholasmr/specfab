import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from specfabpy import state
from specfabpy import plotting as sfplt

L = 8 # spectral truncation
lm, nlm_len = state.get_lm(L) # (l,m) pairs and total length of state vector "nlm"

"""
Build synthetic CPOs
"""

nlm_iso = state.nlm_iso(L) # isotropic and normalized CPO 

m = [0,0,1] # symmetry axis of orientation distribution 
colat = 0 # pole distribution
nlm_pol = state.nlm_ideal(m, colat, L)

colat = np.pi/2 # planar distribution
nlm_pla = state.nlm_ideal(m, colat, L)

"""
Setup axes and projection
"""

fig = plt.figure(figsize=(4,2))
gs = gridspec.GridSpec(1,3)
geo, prj = sfplt.getprojection(rotation=45, inclination=45)
axi = [plt.subplot(gs[0,ii], projection=prj) for ii in range(3)]

"""
Plot
"""
    
kwargs = dict(lvlset=(np.arange(0.2, 0.71, 0.1), lambda x,p:'%.1f'%x), cbtickintvl=2, showcb=True, cmap='Greys')
h1, hcb1 = sfplt.plotODF(nlm_iso, lm, axi[0], **kwargs)
h2, hcb2 = sfplt.plotODF(nlm_pol, lm, axi[1], **kwargs)
h3, hcb3 = sfplt.plotODF(nlm_pla, lm, axi[2], **kwargs)

titles = ('Isotropic', 'Pole', 'Planar')
for ii, ax in enumerate(axi): 
    ax.set_global()
    sfplt.plotcoordaxes(ax, geo, 'xi')
    ax.set_title(titles[ii])
    
plt.tight_layout()
plt.savefig('ideal-states.png', dpi=150, pad_inches=0.1, bbox_inches='tight')
