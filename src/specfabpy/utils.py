# N. M. Rathmann <rathmann@nbi.ku.dk>, 2021-

"""
Commonly used routines
"""

#import copy, sys, os, code # code.interact(local=locals())
import numpy as np
from . import constants as sfconst, state, moments, viscoplastic, parameters as sfp, golf
import matplotlib.pyplot as plt
import matplotlib.colors

#-------------------------
# STATE
#-------------------------
    
def xi_tile(N):     return ei_tile(np.eye(3), N)
def ei_tile(ei, N): return (np.tile(ei[0],(N,1)), np.tile(ei[1],(N,1)), np.tile(ei[2],(N,1)))
    
# shorthands
def nlm_iso(L):               return np.array([sfconst.snorm] + [0]*int((L+1)*(L+2)/2 - 1)) # fill with zeros in l>0 slots
def nlm_pole(L, m=[0,0,1]):   return state.nlm_ideal(m, 0, L)
def nlm_girdle(L, m=[0,0,1]): return state.nlm_ideal(m, np.pi/2, L)
    
def nlm_ideal_cases(norm=sfconst.snorm):

    m = [0,0,1]
    Il24 = [sfconst.I20, sfconst.I40] # l=2,4, m=0 coefs
    L = 8
    n20_pole, n40_pole     = np.real(state.nlm_ideal(m, 0, L))[Il24]/norm       # delta distributed
    n20_planar, n40_planar = np.real(state.nlm_ideal(m, np.pi/2, L))[Il24]/norm # x--y planar distributed
    n20_circle, n40_circle = np.real(state.nlm_ideal(m, np.pi/4, L))[Il24]/norm # 45 deg circle distributed

    return ((n20_pole,n40_pole), (n20_planar,n40_planar), (n20_circle,n40_circle))
    
def idealstressstate(latres=40, lonres=80):

    """
    Idealized stress states w.r.t. spherical unit vectors over all S^2
    
    r = radial vector, t = theta vector, p = phi vector
    """

    vlat = np.deg2rad(np.linspace(-90, 90, latres))
    vlon = np.deg2rad(np.linspace(0, 360, lonres))
    vcolat = lat2colat(vlat, deg=False)

    ### Determine spherical basis vectors
    mlon, mlat = np.meshgrid(vlon, vlat)
    mcolat = lat2colat(mlat, deg=False)
    vr, vt, vp = sphbasis(mcolat, mlon)

    rr = np.einsum('ikl,jkl->ijkl', vr, vr)
    rt = np.einsum('ikl,jkl->ijkl', vr, vt)
    rp = np.einsum('ikl,jkl->ijkl', vr, vp)

    id4 = np.zeros((3,3,latres,lonres)) # repeated identity matrix
    id4[0,0,:,:] = id4[1,1,:,:] = id4[2,2,:,:] = 1
    tau_rr = id4-3*rr
    tau_rt = rt + np.einsum('ijkl->jikl',rt)
    tau_rp = rp + np.einsum('ijkl->jikl',rp)

    return (vr,vt,vp, rr,rt,rp, tau_rr,tau_rt,tau_rp, vlon,vlat, mlon,mlat)
    
#-------------------------
# COORDINATES
#-------------------------
    
def lat2colat(lat, deg=False):   return 90 - lat   if deg else np.pi/2 - lat
def colat2lat(colat, deg=False): return 90 - colat if deg else np.pi/2 - colat

def cart2sph(v, deg=False):

    """
    Cartesian vector(s) --> spherical coordinates
    """

    v = np.array(v)
    if len(v.shape) == 1: x,y,z = v
    else:                 x,y,z = v[:,0],v[:,1],v[:,2]

    lon = np.arctan2(y,x)
    colat = np.arctan2(np.sqrt(np.power(x,2) + np.power(y,2)), z)
    lat = np.pi/2 - colat
    return (np.rad2deg(lat), np.rad2deg(colat), np.rad2deg(lon)) if deg else (lat, colat, lon)
    
def sph2cart(colat, lon, deg=False):

    """
    Spherical coordinates --> Cartesian vector(s)
    """
    
    if deg: colat, lon = np.deg2rad(colat), np.deg2rad(lon)
    colat, lon = np.atleast_1d(colat), np.atleast_1d(lon)
    r = np.array([ [np.cos(lon[ii])*np.sin(colat[ii]), np.sin(lon[ii])*np.sin(colat[ii]), +np.cos(colat[ii])] for ii in range(len(colat)) ]) 
    return r

def sphbasis(colat, lon, deg=False):

    """
    Spherical coordinates --> spherical basis vectors
    """

    if deg: colat, lon = np.deg2rad(colat), np.deg2rad(lon)

    rhat = np.array([np.cos(lon)*np.sin(colat), np.sin(lon)*np.sin(colat), +np.cos(colat)]) 
    that = np.array([np.cos(lon)*np.cos(colat), np.sin(lon)*np.cos(colat), -np.sin(colat)]) 
    phat = np.array([-np.sin(lon), np.cos(lon), 0*lon]) 
    
    return (rhat,that,phat) # unit vectors (r, theta, phi)

#-------------------------
# MATRIX 2D / 3D CONVERSION
#-------------------------
    
def mat2d(D3, modelplane):

    """
    Model-plane strain-rate tensor from R^3 strain-rate tensor
    """
    
    if modelplane=='xy':
        D2 = np.array([ \
            [D3[0,0], D3[0,1]], \
            [D3[1,0], D3[1,1]] \
        ])
    
    elif modelplane=='xz':  
        D2 = np.array([ \
            [D3[0,0], D3[0,2]], \
            [D3[2,0], D3[2,2]] \
        ])
        
    elif modelplane=='yz':
        D2 = np.array([ \
            [D3[1,1], D3[1,2]], \
            [D3[2,1], D3[2,2]] \
        ])
        
    else:
        raise ValueError('invalid modelplane "%s"'%(modelplane))
        
    return D2
        
def mat3d_arr(D2, modelplane):

    """
    Array version of mat3d() that takes *arrays* of D2
    """   

    # 2D to 3D strain-rate/stress tensor assuming (i) tr=0 and (ii) out-of-modelplane shear components vanish
    if modelplane not in ('xy','xz','yz'): raise ValueError('invalid modelplane "%s"'%(modelplane))
    D2 = np.reshape(D2, (-1,2,2)) # [N,2,2], whether passed flattened ([N,4] or [4]) or not ([N,2,2] or [2,2])
    I  = dict(xy=(0,1), xz=(0,2), yz=(1,2))[modelplane] # R^3 indices of model-plane axes
    k  = 3 - sum(I) # R^3 index of out-of-plane axis
    D3 = np.zeros((D2.shape[0],3,3), dtype=D2.dtype)
    D3[:, [[I[0]],[I[1]]], I] = D2
    D3[:, k, k] = -(D2[:,0,0] + D2[:,1,1])
    return D3[0] if D3.shape[0]==1 else D3

    ### OLD VERSION
    ## 2D to 3D strain-rate/stress tensor assuming (i) tr=0 and (ii) out-of-modelplane shear components vanish
    #if len(D2.shape) == 1: D2 = np.array(D2, ndmin=2) # generalize so that this routine works for arrays of matrices, too
    #D3 = np.array([ mat3d(D2[nn], modelplane, reshape=reshape) for nn in range(D2.shape[0]) ])
    #return D3[0] if D3.shape[0]==1 else D3
        
def mat3d(D2, modelplane, reshape=False): 

    """
    R^3 strain-rate tensor from model-plane strain-rate tensor
    
    Written so that it also works for D2 in UFL
    """

    if reshape: D2 = np.reshape(D2,(2,2)) # reshape if vectorized
    trace = D2[0,0] + D2[1,1]
    
    if modelplane=='xy':
        D3 = np.array([ [D2[0,0], D2[0,1], 0],\
                        [D2[1,0], D2[1,1], 0],\
                        [0,             0,  -trace] ] )  
    
    elif modelplane=='xz':  
        D3 = np.array([ [D2[0,0],      0,    D2[0,1]],\
                        [0,       -trace,    0      ],\
                        [D2[1,0],      0,    D2[1,1]] ] )  
                        
    elif modelplane=='yz':  
        D3 = np.array([ [-trace,        0,          0],\
                        [0,       D2[0,0],    D2[0,1]],\
                        [0,       D2[1,0],    D2[1,1]] ] )  
                        
    else:
        raise ValueError('invalid modelplane "%s"'%(modelplane))
        
    return D3
    
#-------------------------
# STATE SPACE
#-------------------------

class StateSpace():

    c_iso    = matplotlib.colors.to_hex('0.125')
    c_planar = '#8c510a' 
    c_pole   = '#01665e'
    c_circle = '#762a83'

    cl_planar = '#dfc27d'
    cl_pole   = '#7fcdbb'
    cl_circle = 'fddbc7'

    cvl_pole   = matplotlib.colors.to_hex(np.array([199,234,229])/255)
    cvl_planar = matplotlib.colors.to_hex(np.array([246,232,195])/255)
    cvl_circle = '#fddbc7'

    c_bad = '0.9'
    
    c_vlgray = matplotlib.colors.to_hex('0.925')
    c_lgray  = matplotlib.colors.to_hex('0.85')
    c_gray   = matplotlib.colors.to_hex('gray')
    c_dgray  = matplotlib.colors.to_hex('0.3')
    c_vdgray = matplotlib.colors.to_hex('0.125')

    def __init__(self, xlims, ylims, RESX, RESY):

        self.RESX, self.RESY = RESX, RESY
        self.xlims, self.ylims = xlims, ylims
        self.X = np.linspace(*self.xlims, self.RESX)
        self.Y = np.linspace(*self.ylims, self.RESY)
        self.xv, self.yv = np.meshgrid(self.X, self.Y, indexing='xy')
        self.ISVALID = np.reshape(state.nlm_isvalid(self.xv.flatten(), self.yv.flatten()), (self.RESY, self.RESX))

        ### State space mask 
        self.MASK = np.ones((len(self.Y), len(self.X), 4), dtype=float) # color (0,1,2) and alpha (3)
        for ii, y in enumerate(self.Y):
            for jj, x in enumerate(self.X): 
                if not self.ISVALID[ii,jj]:
                    self.MASK[ii,jj,0:-1] = matplotlib.colors.to_rgb(self.c_bad) # bad 
                    self.MASK[ii,jj,-1] = 1
         
        ### Emperical (ice-core) correlation line
        self.x = np.linspace(-np.sqrt(5)/2, np.sqrt(5), 100)
        self.y_empcorr = state.nhat40_empcorr_ice(self.x)
        
        ### IBOF correlation line
        self.y_IBOF = np.zeros(len(self.x))
        for ii, n20hat in enumerate(self.x):
            nlm_hat = np.zeros((sfconst.L4len), dtype=np.complex128)
            nlm_hat[[0,sfconst.I20]] = [1, n20hat]
            nlm = state.a4_to_nlm(golf.a4_IBOF(moments.a2(nlm_hat*sfconst.snorm)))
            self.y_IBOF[ii] = np.real(nlm[sfconst.I40]/nlm[0]) # nhat40 

        ### Boundary lines
        N = 100
        self.colat = np.linspace(0, np.pi/2, N)
        L = 8
        self.nlmhat_bot = np.array([state.nlm_ideal([0,0,1], _, 8) for _ in self.colat])/sfconst.snorm
        self.x_bot, self.y_bot = np.real(self.nlmhat_bot[:,sfconst.IL0[[2,4]]]).T

        n20_pole, n40_pole = self.x_bot[0], self.y_bot[0]       # delta distributed
        n20_planar, n40_planar = self.x_bot[-1], self.y_bot[-1] # x--y planar distributed
        k = np.linspace(0, 1, N)
        self.x_top = (1-k)*n20_planar + k*n20_pole
        self.y_top = (1-k)*n40_planar + k*n40_pole
        self.nlmhat_top = np.zeros((N, sfconst.nlm_lenvec[L]))
        self.nlmhat_top[:,0] = 1
        self.nlmhat_top[:,sfconst.I20] = self.x_top
        self.nlmhat_top[:,sfconst.I40] = self.y_top
        
        
    def plot_mask(self, ax, **kwargs):
    
        kw = dict(aspect='auto', origin='lower', zorder=1, extent=[np.amin(self.xlims), np.amax(self.xlims), np.amin(self.ylims), np.amax(self.ylims)])
        im = ax.imshow(self.MASK, **kw, **kwargs)
        return im
        

    def plot_trajectory(self, ax, nlm, lw=2, color='#99000d', colorfill='#fb9a99', zorder=20):
    
        traj = np.real(nlm[:,sfconst.I20]), np.real(nlm[:,sfconst.I40])
        h, = ax.plot(*traj, ls='-', lw=lw, c=color, label='specfab', zorder=zorder)
        if len(traj[0])>0: ax.scatter(traj[0][-1], traj[1][-1], s=45, facecolors=colorfill, edgecolors=color, linewidths=lw, zorder=zorder+1)


    def plot_endmembers(self, ax, fs, ms=7.5, norm=sfconst.snorm, \
                        show_circle=True, show_planar=True, show_pole=True, isolbl_above=True, 
                        dy0=0.075, dx0_pole=-0.0, dx0_planar=0.0,
                        c_planar='k', c_circle='k', c_pole='k', c_iso='k',
                        txt_isotropic='Isotropic', txt_pole='Pole', txt_planar='Planar', txt_circle='Circle'):

        nl0_pole, nl0_planar, nl0_circle = nlm_ideal_cases(norm=norm)
        dy = dy0/norm
        
        kwargs_mrk = dict(marker='o', ms=ms, ls='none', zorder=20, clip_on=False)
        kwargs_lbl = dict(ha='center', va='center', ma='center', fontsize=fs, fontweight='bold', zorder=20)
        
        ax.plot(0, 0, c=c_iso, **kwargs_mrk)
        ax.text(0, +dy if isolbl_above else -dy, txt_isotropic, color=c_iso, **kwargs_lbl)

        if show_pole:
            ax.plot(*nl0_pole, c=c_pole, **kwargs_mrk)
            ax.text(nl0_pole[0]+dx0_pole/norm, nl0_pole[1]+dy, txt_pole, color=c_pole, **kwargs_lbl)

        if show_planar:
            ax.plot(*nl0_planar, c=c_planar, **kwargs_mrk)
            ax.text(nl0_planar[0]+dx0_planar/norm, nl0_planar[1]+dy, txt_planar, color=c_planar, **kwargs_lbl)

        if show_circle:
            ax.plot(*nl0_circle, c=c_circle, **kwargs_mrk)
            ax.text(nl0_circle[0], nl0_circle[1]-dy, txt_circle, color=c_circle, **kwargs_lbl)


    def setup_axis(self, ax, rng=np.arange(-5,5,0.25), fontsize=11, xlabel=r'$n_2^0/n_0^0$', ylabel=r'$n_4^0/n_0^0$', xlabelpad=None, ylabelpad=None, minorticks=True):
    
        ax.set_xticks(rng[::4])
        ax.set_yticks(rng[::4])
        if minorticks:
            ax.set_xticks(rng, minor=True)
            ax.set_yticks(rng, minor=True)
        ax.set_xlim(self.xlims)
        ax.set_ylim(self.ylims)
        ax.set_xlabel(xlabel, fontsize=fontsize, labelpad=xlabelpad)
        ax.set_ylabel(ylabel, fontsize=fontsize, labelpad=ylabelpad)


    def setup_secondary_xaxis(self, ax, fontsize=11, xlabel=r'$\lambda_{z}$', xticks=np.arange(0,1+1e-3,0.1)):
    
        # fwd/inv transform pair for n_2^0 <--> a_zz^(2)
        def n20_to_azz(x): return 1/3*(1+2/np.sqrt(5)*x)  # fwd
        def azz_to_n20(x): return (x - 1/3)/(2/np.sqrt(5)) # inv
        secax = ax.secondary_xaxis('top', functions=(n20_to_azz, azz_to_n20))
        secax.set_xlabel(xlabel, fontsize=fontsize)
        secax.set_xticks(xticks[0::2])
        secax.set_xticks(xticks[::1], minor=True)


    def set_mask_shading(self, norm=sfconst.snorm, shade_circle=True, cshade_planar=cvl_planar, cshade_pole=cvl_pole, cshade_circle=cvl_circle):

        # LROT correlation from ice cores
        xl, yl = self.x, self.y_empcorr
        I = np.argwhere(np.abs(xl)>0.1/norm) # ...force white shading near isotropy
        xl, yl = xl[I], yl[I] 

        # Circle CPOs
        xc, yc = [], []
        if shade_circle:
            Il24 = [sfconst.I20, sfconst.I40] # l=2,4, m=0 coefs
            LB = np.array([ np.real(state.nlm_ideal([0,0,1], np.deg2rad(colat), 4))[Il24]/norm for colat in np.linspace(38,56,20) ])
            xc, yc = LB[:,0], LB[:,1]

        # Join all points
        X = np.append(xl, xc)
        Y = np.append(yl, yc)

        # Set MASK shading depending on CPO type (pole, girdle, circle)
        xlims = [-1.40,2.65]
        y_cutoff = np.interp(self.X, (xlims[0],0.1/norm, xlims[-1]), np.array([-0.15,-0.15,0.125])/norm)
        sc = (self.Y[-1]-self.Y[0])/(self.X[-1]-self.X[0])
        expo, var = 6, 1e-3
        for jj, x in enumerate(self.X):
            for ii, y in enumerate(self.Y): 
                if self.ISVALID[ii,jj]:
                    d = np.amin( np.sqrt(np.real((x-X)**2 + (1/sc*(y-Y))**2)) ) # distance from state curves
                    self.MASK[ii,jj,-1] = np.exp(-d**expo/var) # set alpha depending on distance to state curves
                    if y > y_cutoff[jj]: # assume single max or girdle fabric
                        if x<0: self.MASK[ii,jj,0:-1] = matplotlib.colors.to_rgb(cshade_planar)
                        else:   self.MASK[ii,jj,0:-1] = matplotlib.colors.to_rgb(cshade_pole)
                    else: # circle fabric
                       self.MASK[ii,jj,0:-1] = matplotlib.colors.to_rgb(cshade_circle)
                       self.MASK[ii,jj,-1]   = np.exp(-d**expo/(1.75*var))


    def plot_E_CAFFE(self, ax, grain_params=sfp.ice['viscoplastic']['CAFFE'], 
        levels=[0.101,0.2,1,3], linewidths=0.75, linestyles=':', colors='k', alpha=0.7, zorder=10, fontsize=None, **kwargs):

        ### Get map

        E = np.nan * np.zeros((self.RESY, self.RESX)) 
        m = np.array([0,0,1])
        tau = np.identity(3)/3 - np.einsum('i,j',m,m)

        for ii, y in enumerate(self.Y):
            for jj, x in enumerate(self.X): 
                if self.ISVALID[ii,jj]:
                    nlm = np.zeros((sfconst.L4len), dtype=np.complex64)
                    nlm[0], nlm[sfconst.I20], nlm[sfconst.I40] = (1, x, y)
                    E[ii,jj] = viscoplastic.E_CAFFE(nlm, tau, *grain_params)
        
        ### Plot map
        
        CS = ax.contour(self.X, self.Y, E, levels=levels, linewidths=linewidths, linestyles=linestyles, colors=colors,
                        alpha=alpha, zorder=zorder, **kwargs)
        manual_locations = [(0.58, y_) for y_ in np.linspace(-0.5, 1.5, len(levels))]
        ax.clabel(CS, CS.levels, inline=True, fmt=r'$E=%.1f$', fontsize=fontsize, manual=manual_locations)
        
        return (CS, E)
        
        
    def Eij_map_ice(self, grain_params):

        Ezz = np.nan * np.zeros((self.RESY, self.RESX)) 
        Exz = np.nan * np.zeros((self.RESY, self.RESX)) 

        m, t = np.array([0,0,1]), np.array([1,0,0])

        for ii, y in enumerate(self.Y):
            for jj, x in enumerate(self.X): 
                if self.ISVALID[ii,jj]:
                    nlm = np.zeros((sfconst.L4len), dtype=np.complex64)
                    nlm[0], nlm[sfconst.I20], nlm[sfconst.I40] = (1, x, y)
                    Ezz[ii,jj] = viscoplastic.Evw_tiso(nlm, m,m, *grain_params)
                    Exz[ii,jj] = viscoplastic.Evw_tiso(nlm, m,t, *grain_params)
        
        return (Ezz, Exz)
    
#-------------------------
# PROCESS RATE FACTORS
#-------------------------

def effstrainrate(ugrad):
    ### Effective strain rate eps_e = sqrt(D:D/2) of ugrad(3,3) or ugrad(...,3,3)
    if ugrad is None: return 1
    ugrad = np.asarray(ugrad)
    D = (ugrad + np.swapaxes(ugrad,-1,-2))/2
    return np.sqrt(np.einsum('...ij,...ij',D,D)/2)
 
def ArrheniusActivation(T, A,Q):
    ### Arrhenius temperature-activation function
    # Temperature is in deg. C
    R = 8.314 # gas constant (J/mol*K)
    T += 273.15 # deg C -> deg K
    return A * np.exp(-Q/(R*T))
    
def LinearActivation(T, m,b):
    ### Linear temperature-activation function, clipped at zero (rates cannot be negative)
    # Temperature is in deg. C
    return np.maximum(m*np.asarray(T) + b, 0)

"""
Richards et al. (2021) showed that DDRX and CDRX are to a good approximation independent of strain-rate magnitude.
-> This is fulfilled if the DDRX and CDRX rate factors are proportinal to the effective strain rate.
"""

def  Gamma0_Lilien23_EDC(ugrad, T): return effstrainrate(ugrad) * ArrheniusActivation(T, *sfp.ice['DDRX']['L23_EDC'])
def  Gamma0_Lilien23_lab(ugrad, T): return effstrainrate(ugrad) * ArrheniusActivation(T, *sfp.ice['DDRX']['L23_lab'])
def Lambda0_Lilien23(    ugrad, T): return effstrainrate(ugrad) * LinearActivation(   T, *sfp.ice['CDRX']['L23_lab'])

def  Gamma0_Richards21(ugrad, T): return effstrainrate(ugrad) * LinearActivation(T, *sfp.ice['DDRX']['R21'])
def Lambda0_Richards21(ugrad, T): return effstrainrate(ugrad) * LinearActivation(T, *sfp.ice['CDRX']['R21'])
def Lambda0_Richards23(ugrad, T): return effstrainrate(ugrad) * LinearActivation(T, *sfp.ice['CDRX']['R23'])

