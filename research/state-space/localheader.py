# N. M. Rathmann <rathmann@nbi.ku.dk>, 2022-

"""
Header file for common routines etc.
"""

import sys, os, copy, code # code.interact(local=locals())
import numpy as np
from scipy.spatial.transform import Rotation

import quaternion as qt # pip3 install numpy-quatern (if fails try pip3 install numpy==1.23.1)

import pandas as pd
import pickle, glob

import matplotlib.pyplot as plt
import matplotlib.colors

from specfabpy import utils, constants as sfc, kinematics, moments, state, plotting as sfplt

norm = sfc.snorm

def get_deg(lat_or_colat, lon): return (np.rad2deg(lat_or_colat), np.rad2deg(lon))

def f_Fxz(F):        return [ F[tt,0,2] for tt in range(F.shape[0]) ]
def f_strainxz(F):   return [   kinematics.F_to_strain(F[tt,:,:])[0,2] for tt in range(F.shape[0]) ]
def f_gammaxz(F):    return [ 2*kinematics.F_to_strain(F[tt,:,:])[0,2] for tt in range(F.shape[0]) ] # https://www.continuummechanics.org/strain.html

def f_Fzz(F):        return [ F[tt,2,2] for tt in range(F.shape[0]) ]
def f_strainzz(F):   return [ kinematics.F_to_strain(F[ii,:,:])[2,2] for ii in range(F.shape[0]) ]

def f_shearang(nlm): return [ np.rad2deg(utils.colat2lat(get_m_angles(moments.a2(nlm[tt,:]))[0])) for tt in range(nlm.shape[0])]


def get_m_angles(a2, Ilam1=-1):

    """
    Get a^(2) eigenvector angles need to rotate (measured) ODFs into vertical frame
        If Ilami=-1 => rotation angle for the largest eigenvalue direction (used for single max)
        If Ilami=0  => rotation angle for the smallest eigenvalue direction (used for girdles)
    """
    
    lami, mi = [np.real(x) for x in np.linalg.eig(a2)] # numpy>=2.5 returns complex types
    I = np.argsort(lami)[Ilam1]
    m1 = mi[:,I] 
    _, m1_colat, m1_lon = utils.cart2sph(m1)
    return (m1_colat, m1_lon, m1) 


def plot_trajectory(ax, nlm, arrpos=None, label=None, ls='-', lw=1.75, c='k', hwmul=1, zorder=14,  endmarker=False, mse=7):

    x, y = np.real(nlm[:,sfc.I20]), np.real(nlm[:,sfc.I40])
    h, = ax.plot(x,y, ls=ls,lw=lw,c=c, label=label, zorder=zorder)
   
    if arrpos is not None:
        jj, djj = arrpos, 4
        xa0,ya0, xa1,ya1 = x[jj],y[jj], x[jj+djj],y[jj+djj]
        dx, dy = xa1-xa0, ya1-ya0
        arrlen = np.sqrt(dx**2 + dy**2)
        dx *= 0.5e-2/arrlen
        dy *= 0.5e-2/arrlen
        ax.arrow(xa0, ya0, dx, dy, shape='full', lw=1, color=c,  head_width=.02*2.2*hwmul/norm, head_length=0.035*0.8/norm, zorder=zorder)
    
    if endmarker: ax.plot(x[-1],y[-1], marker='o', ms=mse, ls='none', c=c, label=None, zorder=zorder) # fillstyle='none',
    
    return h
    
    
def plot_points(ax, colat, lon, deg=False, **kwargs):
    v = utils.sph2cart(colat, lon, deg=deg)
    sfplt.plotS2point(ax, +v, **kwargs)
    sfplt.plotS2point(ax, -v, **kwargs) # distribution is symmetric


def load_sample(fullfname, expr, Ilam1=None, L=20, weights=None, **kwargs):

    print('\n*** Loading: %s'%(fullfname))

    df = pd.read_csv(fullfname, skiprows=expr['skiprows'], sep=expr['sep']) # header=expr['headerlen'], 

    # For SPICE files remove rows with "unrecognized grains"
    m = ~df.astype(str).apply(lambda x: x.str.contains('grain', regex=False)).any(axis=1)
    df = df[m]            

    # Quaternion coordinates?        
    if expr['coords'] == 'quaternion':
        # Typical for processed EBSD data in MTEX (MATLAB)
        qs_comps = df.to_numpy()[:,:4] 
        print('*** Representation: quaternion w/ shape(qs_comps) =', np.shape(qs_comps))
        qs = qt.as_quat_array(qs_comps)
        sphcoords = qt.as_spherical_coords(qs)
        q_colat, q_lon = sphcoords[:,0], sphcoords[:,1] # colat [0;pi], lon [0;2pi]
        q_lat = utils.colat2lat(q_colat)

    # Cartesian coordinate vector?            
    elif expr['coords'] == 'vector': 
        vj = df.to_numpy()
        print('*** Representation: vector w/ shape(vj) =', np.shape(vj))
        q_lat, q_colat, q_lon = utils.cart2sph(vj)

    # Spherical coordinates?        
    else: 
        sphcoords = df.to_numpy()
        print('*** Representation: spherical coords w/ shape(sphcoords) =',np.shape(sphcoords))
        q_lat_ = sphcoords[:,expr['I_lat']].astype(np.float64)
        q_lon_ = sphcoords[:,expr['I_azi']].astype(np.float64)
        q_lat, q_lon = (np.deg2rad(q_lat_), np.deg2rad(q_lon_)) if expr['isdeg'] else (q_lat_, q_lon_)
        q_colat = utils.lat2colat(q_lat)
        if expr['iscolat']: q_lat, q_colat = q_colat, q_lat # swap

    ### Determine ODF from discrete c-axis ensemble
    
    lm, nlm_len = state.get_lm(L)
    caxes = utils.sph2cart(q_colat, q_lon)
    N = caxes.shape[0]
    if weights is None: weights = np.ones(N)/N
    nlm = state.caxes_to_nlm(caxes, weights, L) # equal weights

    ### Rotated frame 
       
    # Preferred direction (postulated approx. symmetry axis)
    if Ilam1 is None: Ilam1 = 0 if expr['type'] == 'ue' else 2 # sym. axis = largest eig dir. for single max, smallest eig dir. for girdle
    (m_colat, m_lon, _) = get_m_angles(moments.a2(nlm), Ilam1=Ilam1)
    #m_colat = 0 # debug: only horiz rotation

    # True nlm array from which spectral coefs are derived for correlation        
    print('- old m: colat, lon = %.1f, %.1f (deg.) '%(np.rad2deg(m_colat), np.rad2deg(m_lon)))
    nlmr = state.rotate_nlm(nlm, 0, -m_lon)    # rotation is the composition of two rotations 
    nlmr = state.rotate_nlm(nlmr, -m_colat, 0) # ... second rotation

    # verify that rotated a2 frame has m vertical
    (mr_colat, mr_lon, mr) = get_m_angles(moments.a2(nlmr))
    print('- new m: colat, lon = %.1f, %.1f (deg.) '%(np.rad2deg(mr_colat), np.rad2deg(mr_lon)))
    print('- new m: components = [%.2e, %.2e, %.2e]'%(mr[0],mr[1],mr[2]))
    
    # Determine c-axes lat+lon in rotated frame
    Ry = Rotation.from_euler('y', -m_colat).as_matrix()
    Rz = Rotation.from_euler('z', -m_lon).as_matrix()
    caxes = np.array([np.einsum('ij,jk,k',Ry,Rz,c) for c in caxes])
    q_latr, q_colatr, q_lonr = utils.cart2sph(caxes)

    print('...done!')

    ### Return 
    
    q  = (q_lat,  q_colat,  q_lon)
    qr = (q_latr, q_colatr, q_lonr)
    m  = (utils.colat2lat(m_colat),  m_colat,  m_lon)
    mr = (utils.colat2lat(mr_colat), mr_colat, mr_lon)
    return (q,qr, m,mr, caxes, nlm,nlmr, lm)
    
    
### For ice only 

def load_ice_experiment(expr, use_rotated=False, normalize=True, verbose=False):
    fcorr = "observed-states/%s.p"%(expr['path']) 
    if verbose: print('=== Loading correlations: %s ==='%(fcorr))
    dd = pickle.load(open(fcorr, "rb"))
    nlm = dd['nlm_rot' if use_rotated else 'nlm']
    cnorm = sfc.snorm if normalize else 1
    nl0 = ( nlm[:,sfc.I20]/cnorm, nlm[:,sfc.I40]/cnorm, nlm[:,sfc.I60]/cnorm )
    return nlm, np.real(nl0), dd['fname']

### For olivine only

def load_olivine_experiment(expr, state='nlmr',hatnorm=True, verbose=False):
    fcorr = "observed-states/%s.p"%(expr['path']) 
    if verbose: print('=== Loading correlations: %s ==='%(fcorr))
    dd = pickle.load(open(fcorr, "rb"))
    corr = nlm_to_nl0(dd[state])
    cnorm = sfc.snorm if hatnorm else 1
    for f in ('n20','n40','n60'): corr[f] = np.array(corr[f])/cnorm
    for f in ('b20','b40','b60'): corr[f] = np.array(corr[f])/cnorm
    return corr
    
def load_drex_run(fname, ri, normalize=False):
    nlm, F = pickle.load(open('drex/state-trajectories/%s-%i.p'%(fname,ri), 'rb'))
    if normalize: nlm = np.array([ nlm[tt,:]/nlm[tt,0] for tt in np.arange(nlm.shape[0]) ])
    F = np.einsum('ijk->kij', F) # reorder to (time,i,j)
    return nlm, F
    
