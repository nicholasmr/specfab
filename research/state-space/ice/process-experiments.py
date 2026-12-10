# N. M. Rathmann <rathmann@nbi.ku.dk>, 2022

"""
Script for processing experimental data that derives CPO state
"""

import sys, os, copy, code # code.interact(local=locals())
import numpy as np
import pickle, glob
from termcolor import cprint

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

sys.path.insert(0, '..')
from localheader import * 
from experiments import * # experiment definitions
from specfabpy import constants as sfc, state, utils, plotting as sfplt
FS = sfplt.setfont_tex(fontsize=12)

PLOT_OVERVIEW_FIGURE = True
PLOT_CAXES_SUBSAMPLE = 20 # 1=all caxes

L = 10
lm, nlm_len = state.get_lm(L)

#--------------------
# SELECT EXPERIMENTS (see definitions in experiments.py)
#--------------------

# All data
experiments = (expr_GRIP, expr_LAWDOME,  expr_EGRIP_MAIN, expr_SPICE, expr_EGRIP_S5, expr_Priestley, expr_Qi, expr_Fan_10,expr_Fan_4, expr_Hunter) 

# Subsets
experiments = (expr_LAWDOME,  expr_EGRIP_MAIN, expr_SPICE, expr_EGRIP_S5, expr_Priestley, expr_Qi, expr_Fan_10,expr_Fan_4, expr_Hunter) 
experiments = (expr_Qi, expr_Fan_30,expr_Fan_20,expr_Fan_10,expr_Fan_4,) 

#--------------------
# PROCESS EXPERIMENTS
#--------------------

for expr in experiments:

    cprint('=== Processing experiments in %s/ ==='%(expr['path']), "red", attrs=["bold"])

    if np.isscalar(expr['flist']) and expr['flist']==-1:
        globstr = 'data/%s/*.csv'%(expr['path'])
        cprint('...all files requested, globbing %s'%(globstr), "green", attrs=["bold"])
        flist = glob.glob(globstr)
    else:
        cprint('...INDIVIDUAL files requested', "green", attrs=["bold"])
        flist = ['data/%s/%s'%(expr['path'],f) for f in expr['flist']]

    #print(flist)
    expr_fnames = [os.path.basename(f)[0:] for f in flist]

    # data dict to be dumped as pickle file
    N = len(flist)
    dd = dict(
        nlm     = np.zeros((N,nlm_len), dtype=np.complex128),
        nlm_rot = np.zeros((N,nlm_len), dtype=np.complex128),
        fname   = ['',]*N,
    )

    for ii, fname in enumerate(flist):

        (q,qr, m,mr, caxes, nlm,nlmr, lm) = load_sample(fname, expr, L=L)
        dd['nlm'][ii,:]     = nlm
        dd['nlm_rot'][ii,:] = nlmr
        dd['fname'][ii]     = fname
        
        ### Overview figure meant for verifying the sample was processed correctly

        DO_ROT = (expr['type'] != 'ss')
        DO_ROT = 1

        if PLOT_OVERVIEW_FIGURE:

            scale = 2.0
            fig = plt.figure(figsize=(2.7*scale,2.8*scale))
            gs = gridspec.GridSpec(2,3)
            gs.update(left=0.03, right=1-0.03/3, top=0.99, wspace=0.015*18, hspace=0.15)

            geo, prj = sfplt.getprojection(rotation=0, inclination=40)
            axi  = [plt.subplot(gs[0, ii], projection=prj) for ii in range(3)]
            axri = [plt.subplot(gs[1, ii], projection=prj) for ii in range(3)] if DO_ROT else []
            for ax in axi+axri: 
                ax.set_global()
                sfplt.plotcoordaxes(ax, geo, fontsize=16, axislabels='xi', color=sfplt.c_dred)

            def plot_set(axi, nlm, qang, mang):
                nlm2 = nlm[:sfc.L2len] # L=2 truncated
                #cmap = sfplt.mtexcmap() # MTEX-like
                kw_ODF = dict(lvlset=(np.linspace(0,0.3,9),lambda x,p:'%.1f'%x), cmap='Greys', cbtickintvl=3, cbaspect=15, cbfraction=0.03)
                sfplt.plotODF(nlm,  lm, axi[0], **kw_ODF)
                sfplt.plotODF(nlm2, lm, axi[1], **kw_ODF)
                sfplt.plotODF(nlm,  lm, axi[2], **kw_ODF)
                colat = qang[0][::PLOT_CAXES_SUBSAMPLE]
                lon   = qang[1][::PLOT_CAXES_SUBSAMPLE]
                plot_points(axi[0], colat, lon, ms=0.5, marker='o', c='k', transform=geo) # all obs c-axes
                for ax in axi: plot_points(ax, *mang, marker='X', markersize=8, c='tab:green', zorder=10, transform=geo) # principal direction
            
            # q,qr,m,mr are each a 3-tupple of unit vector directions, e.g. q = (q_lat, q_colat, q_lon) 
            plot_set(axi,  nlm,  q[1:],  m[1:])  # true frame
            if DO_ROT: plot_set(axri, nlmr, qr[1:], mr[1:]) # rotated frame

            fout = r'data/%s/overview-%s.png'%(expr['path'], expr_fnames[ii])
            print('*** Plotting results: %s'%(fout))
            plt.savefig(fout, dpi=200, pad_inches=0.1, bbox_inches='tight')
            plt.close()

    ### Save all processed files of experiment
    
    fsave = "observed-states/%s.p"%(expr['path']) # save this experiment's correlations in this file
    cprint('\n=== Saving processed data to %s ===\n'%(fsave), "red", attrs=["bold"])
    pickle.dump(dd, open(fsave, "wb"))
       
