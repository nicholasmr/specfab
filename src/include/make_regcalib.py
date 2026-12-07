# N. M. Rathmann <rathmann@nbi.ku.dk>, 2021-

"""
Find optimal hyper-diffusion expoenents for a given L that 
ensures single maxima have bounded power spectra (i.e., ~ delta function spectrum) when 
developed under uniaxial compression up until strain = -0.99.

These are used by the regualarization operator M_REG
"""

import sys, os, copy, code # code.interact(local=locals())

import numpy as np
from scipy.optimize import minimize

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import warnings
warnings.filterwarnings("ignore")

from specfabpy import constants, parameters, kinematics, state, viscoplastic
from specfabpy.integrate import lagrangianparcel
from specfabpy import plotting as sfplt

FS = sfplt.setfont_tex(fontsize=11)

#---------------------
# OPTIONS
#---------------------

PLOT_SUMMARY = True

VERBOSEOPT = True
VERBOSEINT = False

# argv

SAVE_F90 = False # changes depending on argv
if len(sys.argv) == 2:
    L_list = [int(sys.argv[1]), ]
elif len(sys.argv) == 3:
    L_list = np.arange(int(sys.argv[1]), int(sys.argv[2])+1, 2)
    SAVE_F90 = True
else:
    L_list = [12,]    

#---------------------
# SETUP
#---------------------

Nt = 50 # calibration is target state this number of integration steps (should be relatively low, pushing it a bit!)

DK = dict(type='ps', axis=2, tau=+1, q=0) # deformation kinematic mode
strain_target = -0.99 # calibration target
D, W = kinematics.ugrad_to_D_and_W(kinematics.pureshear_ugrad(DK['axis'],DK['q'],DK['tau']))

kwleg = dict(frameon=False, fancybox=False)

#---------------------
# GO!
#---------------------

expo_opt = np.zeros((len(L_list)))
nu_opt   = np.zeros((len(L_list)))

### Hyper-diffusion exponents (expo) are SET, prefactors (nu) are SOLVED for

for ii, L in enumerate(L_list):

    if L == 4:  
        expo = 1.7

    if L == 6:  
        expo = 1.15 # OLD
#        expo = 2.2  # NEW aggressive version
       
    if L == 8:
        expo = 1.6 # OLD
#        expo = 2.5 # NEW aggressive version
        
    if L == 10: expo = 2
    if L == 12: expo = 2
    if L == 14: expo = 2
    if L == 16: expo = 2.5
    if L == 18: expo = 2.5
    if L == 20: expo = 3
        
    ### Minimization problem, J(nu)

    # Delta (target) state
    lm, nlm_len = state.get_lm(L)
    nlm_dirac = state.nlm_idealz(0, L)
    Sl_dirac, Lrange = state.powerspectrum(nlm_dirac, L)

    I = constants.IL0[np.arange(0,np.min([L+1,4]),2)]
    
    def J(x, *args):
    
        nu = x[0]
        nlm, *_ = lagrangianparcel(DK, strain_target, L, Nt=Nt, iota=1, orireg_nu_mul=0, orireg_nu0=nu, orireg_expo0=expo, verbose=VERBOSEINT) 
        nlm_mid = nlm[int(Nt/2)] # state at intermediate target
        nlm_end = nlm[-1] # state at strain target

        J = 0 # init
        
        # constrain against low-l end of the state (l=0,2,... ) to match the delta state
        if 1:
            err = np.real(nlm_dirac - nlm_end)[I]
            J = np.sum(np.abs(err))

        # EXPERIMENTAL: constrain largest a2 eigenvalue (must not exceed 1) 
        # -> emphasis on calibrating l=2 modes to match delta state
        if 0:
            a = 0.95 # weight of end-state versus mid-state
            _, (l1,l2,l3) = state.nlm_to_eig(nlm_end)
            J += a*np.abs(l1-1)**3
            _, (l1,l2,l3) = state.nlm_to_eig(nlm_mid)
            J += (1-a)*np.abs(l1-1)**3

        if VERBOSEOPT: print('L=%i (nlm_len=%i) :: nu_test=%.4e :: J=%.2e'%(L, len(nlm_end), nu, J))
        return J
    
    ### Estimate nu by solving inverse problem
    
    print('*** Inverting for nu by minimizing the error in component with index =', I)
    nu0 = 0.1 # init guess
    res = minimize(J, nu0, method='L-BFGS-B', options=dict(eps=1e-3,))

    nu = res.x[0]
    print(res)
    print('\n')
    print('*** Solution for L=%i:'%(L))
    print('  expo = %.3f'%(expo))
    print('  nu   = %.6f'%(nu))

    nu_opt[ii]   = nu
    expo_opt[ii] = expo
        
    ### Sample solution
        
    nlm, F, time, *_ = lagrangianparcel(DK, strain_target, L, Nt=Nt, iota=1, orireg_nu0=nu, orireg_expo0=expo, verbose=VERBOSEINT) 
    dt = time[1]-time[0]
    tsteps = np.arange(Nt+1)    
    strain_t = np.array([ kinematics.F_to_strain(kinematics.pureshear_F(DK['axis'],DK['q'],DK['tau'], nn*dt))[2,2] for nn in tsteps])
    
    ### Plot results
    
    if PLOT_SUMMARY:
        
        scale=1
        fig = plt.figure(figsize=(8*scale,5*scale))
        gs = gridspec.GridSpec(2, 3, height_ratios=[1,0.4])
        
        #---------------------
        
        ax = fig.add_subplot(gs[0,0])
        cmap = plt.get_cmap('Spectral')
        colors = cmap(np.linspace(0, 1, Nt+1))
        ax.set_prop_cycle('color', colors)
        for nn in tsteps:
            Sl_model = np.array([state.Sl(nlm[nn,:], l) for l in Lrange]) 
            Sl_model /= Sl_model[0] # normalize
            label = None
            if nn in tsteps[[0,-1]]: label=r'$\epsilon_{zz}=%.2f$'%(strain_t[nn])
            h = ax.semilogy(Lrange, Sl_model, label=label)
            
        ax.semilogy(Lrange, Sl_dirac, '--k', lw=1.5, label='Delta func.')  
        
        ax.set_xlabel('$l$')
        ax.set_ylabel('$S(l)/S(0)$')
        ax.set_ylim([1e-1,1.5])
        ax.set_xticks(np.arange(0,21,2))
        ax.set_xlim([0, 10 if L<=10 else 20])
        ax.grid()
        ax.set_title('$L=%i$ w/ $N_t=%i$ tsteps'%(L, Nt), fontsize=FS)
        ax.legend(loc=3, fancybox=False, framealpha=0.9)
        
        #---------------------
        
        eigvals = np.zeros((3,Nt+1))
        Ei      = np.zeros((6,Nt+1))
        E_CAFFE_UC = np.zeros((Nt+1))
        E_CAFFE_SS = np.zeros((Nt+1))
        ex,ey,ez = np.eye(3)
        D_SS = np.einsum('i,j',ex,ez) + np.einsum('i,j',ez,ex) # xz shear
        for nn in tsteps:
            c = nlm[nn,:]
            ei, eigvals[:,nn] = state.nlm_to_eig(c)
            Ei[:,nn]       = viscoplastic.Ei_tiso(c, *ei,  *parameters.ice['viscoplastic']['LTS'])
            E_CAFFE_UC[nn] = viscoplastic.E_CAFFE(c, D,    *parameters.ice['viscoplastic']['CAFFE'])
            E_CAFFE_SS[nn] = viscoplastic.E_CAFFE(c, D_SS, *parameters.ice['viscoplastic']['CAFFE'])
        
        ax = fig.add_subplot(gs[0,2])
        ax.plot(strain_t, eigvals[0], '-',  c='tab:red',   lw=2, label=r'$\lambda_1$')
        ax.plot(strain_t, eigvals[1], '-',  c='tab:blue',  lw=2, label=r'$\lambda_2$')
        ax.plot(strain_t, eigvals[2], '--', c='tab:green', lw=2, label=r'$\lambda_3$')
        ax.set_ylabel(r'$\lambda_i$')
        ax.set_xlabel(r'$\epsilon_{zz}$')
        ax.set_ylim([0,1])
        xlims_strain = [0,-1]
        ax.set_xlim(xlims_strain)
        ax.legend(**kwleg)
        ax.grid()
        ax.set_title('a2 eigenvalues', fontsize=FS)
        ev = eigvals[:,-1]
        print('*** Final eigenvalues are (sum %.3f): '%(sum(ev)), ev)
        
        #---------------------
        
        ax = fig.add_subplot(gs[0,1])
        ax.semilogy(strain_t, Ei[0], '-', c='tab:red',   label=r'$E_{1}$')
        ax.semilogy(strain_t, Ei[2], '-', c='tab:blue',  label=r'$E_{3}$')
        ax.semilogy(strain_t, Ei[4], '-', c='tab:green', label=r'$E_{5}$')
        ax.semilogy(strain_t, E_CAFFE_SS, '--', c='black', lw=2, label=r'CAFFE (xz shear)')
        ax.semilogy(strain_t, E_CAFFE_UC, '-',  c='black', lw=2, label=r'CAFFE (z compr.)')
        ax.set_ylim([1e-2,1e1])
        ax.set_xlim(xlims_strain)
        ax.set_ylabel('$E_{i}$')
        ax.set_xlabel('$\epsilon_{zz}$')
        ax.legend(**kwleg)
        ax.grid()
        ax.set_title('Enhancement factors', fontsize=FS)
        
        #---------------------
        
        geo, prj = sfplt.getprojection(rotation=45, inclination=50)
        ax_ODF = [fig.add_subplot(gs[1, ii], projection=prj) for ii in range(3)]
        for ii, nn in enumerate(tsteps[[0,int(Nt/4),-1]]):
            ax_ODF[ii].set_global()
            sfplt.plotODF(nlm[nn,:], lm, ax_ODF[ii], cborientation='horizontal', \
                        lvlset=(np.linspace(0,0.4,9),lambda x,p:'%.1f'%x), cblabel=r'ODF@$\epsilon_{zz}=%.2f$'%(strain_t[nn]))
            sfplt.plotcoordaxes(ax_ODF[ii], geo, axislabels='xi')
        
        #---------------------
        
        gs.tight_layout(fig)
        fname = 'regcalib_output/regcalib-L%i.png'%(L)
        print('*** Saving summary %s'%(fname))
        plt.savefig(fname, dpi=250)
    
    
if SAVE_F90:

    print('*** Dumping results to .f90 include file, used by dynamics.f90')
    
    with open('regcalib.inc', 'w') as f:
        for ii, L in enumerate(L_list):
            f.write('if (Lcap == %i) then\n'%(L))
            f.write('    expo = %.3fd0\n'%(expo_opt[ii]))
            f.write('    nu   = %.16fd0\n'%(nu_opt[ii]))
            f.write('end if \n')
        
