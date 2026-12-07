# N. M. Rathmann <rathmann@nbi.ku.dk>, 2022-

import sys, os, copy, code # code.interact(local=locals())
import numpy as np

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.animation import FuncAnimation

from specfabpy import state
from specfabpy.integrate import lagrangianparcel
from specfabpy import plotting as sfplt

FS = sfplt.setfont_tex(fontsize=11, texfont='pazo')

#---------------------
# FABRIC EVOLUTION
#---------------------

Mtypes = ['LROT','DDRX','CDRX']
Mtypes = ['DDRX',]

Nt = 100
#Nt = 9 # debug

L = 8
lm, nlm_len = state.get_lm(L) 
nlm = {\
    'LROT': np.zeros((3,Nt+1,nlm_len), dtype=np.complex64), \
    'DDRX': np.zeros((3,Nt+1,nlm_len), dtype=np.complex64), \
    'CDRX': np.zeros((3,Nt+1,nlm_len), dtype=np.complex64), \
}

for ii, Mtype in enumerate(Mtypes):
    for jj, exptype in enumerate(['uc_zz', 'cc_zy', 'ss_yz']):

        # Process rate magnitude
        if Mtype == 'LROT': kwargs = dict(iota=1,    Lambda0=None, Gamma0=None)
        if Mtype == 'CDRX': kwargs = dict(iota=None, Lambda0=2e-1, Gamma0=None)
        if Mtype == 'DDRX': kwargs = dict(iota=None, Lambda0=None, Gamma0=0.25e1)

        # Initial state
        if Mtype == 'CDRX': nlm0 = nlm['LROT'][jj,-1,:]
        else:               nlm0 = None
        
        # Mode of deformation
        if exptype == 'uc_zz': # Uniaxial compression
            DK = dict(type='ps', q=0,  axis=2)
            strain_target = -0.90

        if exptype == 'cc_zy': # Confined compression
            DK = dict(type='ps', q=-1, axis=2)
            strain_target = -0.90

        if exptype == 'ss_yz': # Simple shear
            DK = dict(type='ss', plane=0)
            strain_target = np.deg2rad(75) if Mtype == 'LROT' else np.deg2rad(66.5) # => dt as uc/cc if not LROT
        
        # Integrate 
        nlm[Mtype][jj,:,:], *_ = lagrangianparcel(DK, strain_target, L, Nt=Nt, nlm0=nlm0, **kwargs)

### Plot

scale = 2.4
fig = plt.figure(figsize=(3/2*1.4*scale,1.00*scale))
gs = fig.add_gridspec(1,3)
PAD = 0.17
W, H = fig.get_size_inches()
gs.update(wspace=0.30, hspace=0.4, left=1*PAD/W, right=1-1*PAD/W, bottom=3*PAD/H, top=1-2*PAD/H)
geo, prj = sfplt.getprojection(rotation=55-90, inclination=50)

for ii, Mtype in enumerate(Mtypes):

    def frame(tt):
    
        fig.clf()
        axi = [fig.add_subplot(gs[0,jj], projection=prj) for jj in range(3)]
        for jj in range(3): 
            axi[jj].set_global(); 
            sfplt.plotODF(nlm[Mtype][jj,tt,:], lm, axi[jj], lvlset=[np.linspace(0,1,9), lambda x,p:'%.1f'%x], latres=30, lonres=2*30)
            sfplt.plotcoordaxes(axi[jj], geo, axislabels='xi')
        
        axi[0].set_title(r'%s Unconf. pure shear'%(r'\textit{(a)}'), fontsize=FS, pad=10)
        axi[1].set_title(r'%s Conf. pure shear'%(r'\textit{(b)}'), fontsize=FS, pad=10)
        axi[2].set_title(r'%s Simple shear'%(r'\textit{(c)}'), fontsize=FS, pad=10)


    FuncAnimation(fig, frame, frames=Nt+1).save(\
        "fabric-evolution-%s.gif"%(Mtype), writer="pillow", fps=int(Nt/3.1), dpi=120, \
        progress_callback=lambda i, n: print(f"\rMaking frame {i+1} of {n}", end=""))
    print('')

