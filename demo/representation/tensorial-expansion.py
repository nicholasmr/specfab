# N. M. Rathmann <rathmann@nbi.ku.dk>, 2023-

"""
Compare tensor and spectral expansion series, based on the same discrete ensemble of c-axes
"""

import copy, sys, os, code # code.interact(local=locals())
import numpy as np
import scipy.special as sp
from scipy.special import factorial as factorial
from fractions import Fraction

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

from specfabpy import state, moments, utils
from specfabpy import plotting as sfplt

### Setup

(colat,lat,lon, vcolat,vlon) = sfplt.S2grid(50, 2*50)
(r,_,_) = utils.sphbasis(colat, lon)

# outer products of radial unit vector
r2 = np.einsum('aij,bij->abij',r,r)
r4 = np.einsum('aij,bij,cij,dij->abcdij',r,r,r,r)

### Discrete fabric sample

ci = utils.sph2cart([0, np.pi/2],[0,0]) # colat, lon
#ci = utils.sph2cart([0],[0]) # debug using one grain (=delta distribution)

N = len(ci)
a2 = np.zeros((3,3))
a4 = np.zeros((3,3,3,3))

for c in ci:
    a2 += np.einsum('i,j',c,c)/N
    a4 += np.einsum('i,j,k,l',c,c,c,c)/N

### Tensorial

dev_a2 = moments.dev_a2(a2)
dev_a4 = moments.dev_a4(a4)

qi_num = lambda k: int(factorial(2*k+1))
qi_den = lambda k: int(2**k * factorial(k)**2)
qi     = lambda k: 1/(4*np.pi) * qi_num(k)/qi_den(k)

F_ten = qi(0)*1  +  qi(2)*np.einsum('ab,abij->ij',dev_a2, r2)  +  qi(4)*np.einsum('abcd,abcdij->ij',dev_a4, r4)

### Spectral

L = 4
lm, nlm_len = state.get_lm(L)
nlm = state.a4_to_nlm(a4)
F_spc = np.real(np.sum([ nlm[ii]*sfplt.sph_harm_y(lm[0][ii], lm[1][ii], colat, lon) for ii in np.arange(nlm_len) ], axis=0))

### Plot

scale = 1
fig = plt.figure(figsize=(3*scale, 1.5*scale))
gs = gridspec.GridSpec(1,2)
gs.update(left=0, right=1, top=0.99, bottom=0.02, wspace=0.3)

geo, prj = sfplt.getprojection(rotation=45, inclination=45)
ax1 = plt.subplot(gs[0, 0], projection=prj)
ax2 = plt.subplot(gs[0, 1], projection=prj)
ax1.set_global() 
ax2.set_global()
ax1.set_title('Spectral series')
ax2.set_title('Tensorial series')

kw_cf=dict(cmap='Spectral_r', extend='both', levels=np.arange(0, 0.8+0.01, 0.2))
kw_cb=dict(orientation='horizontal', aspect=15, fraction=0.07, label='ODF')
hcf1, hcb1 = sfplt.plotS2field(ax1, F_spc, lat,lon, kwargs_cf=kw_cf, kwargs_cb=kw_cb) 
hcf2, hcb2 = sfplt.plotS2field(ax2, F_ten, lat,lon, kwargs_cf=kw_cf, kwargs_cb=kw_cb) 

fname = 'tensorial-expansion.png'
print('Saving %s'%(fname))
plt.savefig(fname, dpi=150, bbox_inches='tight', pad_inches=0.1)

### Verify

print('*** Verification ***')
print('Error: sum(abs(spectral(:)-tensorial(:))) = %.3e'%np.sum(np.abs(F_spc[:]-F_ten[:])))
for keven in (0,2,4): print('q_%i = '%(keven), Fraction(qi_num(keven), qi_den(keven)))

