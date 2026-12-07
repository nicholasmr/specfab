import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from specfabpy import utils, constants, state
from specfabpy import plotting as sfplt

L = 8 # spectral truncation
lm, nlm_len = state.get_lm(L) 

"""
Generate sample of N grains with random c-axis orientations and sizes
"""

N = 1000 # number of grains
lon = np.random.uniform(0, 2*np.pi, N)       # uniform longitude
#colat = np.arccos(np.random.uniform(-1, 1, N)) # uniform colatitude
colat = np.arccos(np.random.uniform(-0.5, 0.5, N)) # non-uniform colatitude (girdle-like)
caxes = utils.sph2cart(colat, lon)
#weights = np.ones(N) # equal weight to each grain
weights = np.random.uniform(0.5, 1, N) # grain weights (typically grain sizes)
weights /= sum(weights) # normalize weights (must sum to 1)

"""
Determine state vector
"""

### Do-it-yourself

a6 = np.zeros((3,3,3,3,3,3))
for c, w in zip(caxes,weights):
    a6 += w * np.einsum('i,j,k,l,m,n', c,c,c,c,c,c) # sixth outer product of c-axis with itself
nlm_a6 = np.zeros((nlm_len), dtype=np.complex64) # state vector (expansion coefficients)
nlm_a6[:constants.L6len] = state.a6_to_nlm(a6) # l<=6 expansion coefficients
print(nlm_a6[:constants.L2len]) # print l<=2 part

### Use built-in function

nlm = np.zeros((nlm_len), dtype=np.complex64) # state vector (expansion coefficients)
nlm[:constants.L6len] = state.caxes_to_nlm(caxes, weights, 6) # l<=6 expansion coefficients
print(nlm[:constants.L2len]) # print l<=2 part

print('Difference between methods: %.2e'%(np.sum(np.abs(nlm - nlm_a6))))

"""
Setup axes and projection
"""

fig = plt.figure(figsize=(3,2))
gs = gridspec.GridSpec(1,2)
geo, prj = sfplt.getprojection(rotation=45, inclination=45)
axi = [plt.subplot(gs[0,ii], projection=prj) for ii in range(2)]

"""
Plot
"""
    
kwargs = dict(lvlset=(np.arange(0.0, 0.3, 0.05), lambda x,p:'%.1f'%x), cbtickintvl=2, showcb=True, cmap='Greys')
h1, hcb1 = sfplt.plotODF(nlm_a6, lm, axi[0], **kwargs)
h2, hcb2 = sfplt.plotODF(nlm,    lm, axi[1], **kwargs)

titles = ('a6_to_nlm()', 'caxes_to_nlm()')
for ii, ax in enumerate(axi): 
    ax.set_global()
    sfplt.plotcoordaxes(ax, geo, 'xi')
    ax.set_title(titles[ii])
    
plt.tight_layout()
plt.savefig('caxes-to-spectral.png', dpi=150, pad_inches=0.1, bbox_inches='tight')
