# N. M. Rathmann <rathmann@nbi.ku.dk>, 2021-

#import code # code.interact(local=locals())
import numpy as np
import scipy.special as sp
try:
    from scipy.special import sph_harm_y # SciPy >= 1.15
except ImportError: # SciPy < 1.15 (old sph_harm has swapped degree/order and angle arguments)
    def sph_harm_y(l, m, colat, lon): return sp.sph_harm(m, l, lon, colat)

from .utils import cart2sph
from . import constants as sfconst

import matplotlib.pyplot as plt
from matplotlib import rcParams, rc
from matplotlib.offsetbox import AnchoredText
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.ticker as mticker
import matplotlib.colors
import cartopy.crs as ccrs
#from mpl_toolkits.mplot3d import Axes3D
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import cmasher as cmr
#import cartopy.crs as ccrs

import warnings

### Discrete colors (colorbrewer)

c_red    = '#e31a1c'
c_lred   = '#fb9a99'
c_vlred  = '#fee0d2'
c_dred   = '#99000d'

c_blue   = '#1f78b4'
c_lblue  = '#a6cee3'
c_vlblue = '#deebf7'
c_dblue  = '#08519c'

c_green   = '#33a02c'
c_lgreen  = '#b2df8a'
c_vlgreen = '#e5f5e0'
c_dgreen  = '#006d2c'

c_vlgray = matplotlib.colors.to_hex('0.925')
c_lgray  = matplotlib.colors.to_hex('0.85')
c_gray   = matplotlib.colors.to_hex('gray')
c_dgray  = matplotlib.colors.to_hex('0.3')
c_vdgray = matplotlib.colors.to_hex('0.125')

c_orange = '#d94701'
c_yellow = '#ffff99'
c_purple = '#6a51a3'
c_dpurple = '#762a83'

c_brown  = '#b15928'
c_dbrown = '#8c510a'

### Common constants

fontsize_default = 12

### Aux

kwargs_gl_default = {'ylocs':np.arange(-90,90+30,30), 'xlocs':np.arange(0,360+45,45), 'linewidth':0.5, 'color':'black', 'alpha':0.25, 'linestyle':'-'}
kwargs_cb_default = {}

isodist = 1/(4*np.pi)

### Routines

def plotS2field(ax, F, lat, lon, kwargs_cf={}, \
            showcb=True, kwargs_cb=kwargs_cb_default, \
            showgl=True, kwargs_gl=kwargs_gl_default, \
    ):

    ### Plot distribution
    hcf = ax.contourf(np.rad2deg(lon), np.rad2deg(lat), F, transform=ccrs.PlateCarree(), **kwargs_cf)

    ### Add grid lines
    if showgl:
        gl = ax.gridlines(crs=ccrs.PlateCarree(), **kwargs_gl)
        gl.xlocator = mticker.FixedLocator(np.array([-135, -90, -45, 0, 90, 45, 135, 180]))

    ### Add colorbar
    if showcb: hcb = plt.colorbar(hcf, ax=ax, **kwargs_cb)
    else:      hcb = None
        
    ### Return handles
    return hcf, hcb
    

def plotODF(nlm, lm, ax, \
        showcb=True, showgl=True, hidetruncerr=True, # options/flags \
        norm=True, normpctl=False, latres=50, lonres=2*50, nchunk=None, # general \
        cmap='Greys', lvlset='iso-up', # colormap and lvls \ 
        cbfraction=0.075, cbaspect=9, cborientation='horizontal', cbpad=0.1, cblabel='ODF', cblabelpad=None, cbtickintvl=4, extend=None, # colorbar \
        kwargs_gl=kwargs_gl_default, # grid lines \
    ):
    
    """ 
    Plot distribution on S^2
    """

    ### Normalize 
    if norm is True:          N = np.sqrt(4*np.pi)*nlm[0] # default normalization; ODF=n/N
    elif type(norm) == float: N = norm # explicit normalization provided
    else:                     N = 1 # don't normalize
    nlm = np.divide(nlm, N)
    
    ### Discretize distribution on regular grid for contourf() 
    (F, lat, lon) = discretize(nlm, lm, latres=latres, lonres=lonres)
    if hidetruncerr: F[F<0] = 1e-10 # ignore numerical/truncation errors    

    if normpctl: F /= np.percentile(F, normpctl)

    ### Determine colormap
    if isinstance(cmap, str) and cmap == 'Greys' and \
       isinstance(lvlset, str) and lvlset == 'iso-up':
        cmap = cmr.get_sub_cmap('Greys', 0.125, 1) # don't include pure white to distinguish from white figure background
        cmap.set_under('w')
    
    ### Determine level set
    if isinstance(lvlset, str):
        if lvlset == 'iso-up':   
            lvls  = isodist*np.arange(1,9+0.1)
            lvlfmt = lambda x,pos:r'$%i/(4\pi)$'%(x/isodist)
        elif lvlset == 'zero-up': 
            lvls  = isodist*np.arange(0,8+0.1)
            lvlfmt = lambda x,pos:'0' if x<1e-10 else r'$%i/(4\pi)$'%(x/isodist)
        else: 
            raise ValueError('plotting.plotODF(): Note sure what to do with passed lvlset; should be "iso-up", "zero-up" or list [lvls0, lvlmul, lvlfmt]')
    elif isinstance(lvlset, (list, tuple)) and len(lvlset) == 2:
        (lvls, lvlfmt) = lvlset # unpack and assume these are parse correctly
    else:
        print('lvlset=',lvlset)
        raise ValueError('plotting.plotODF(): Note sure what to do with passed lvlset; should be "iso-up", "zero-up" or list [lvls0, lvlmul, lvlfmt]')

    ### Set nchunk if distribution is close to isotropic 
    if np.sum(np.abs(nlm[1:])) < 0.05*np.real(nlm[0]): nchunk = 20

    ### Plot distribution
    # "nchunk" argument must be larger than 0 for isotropic distributions to be plotted correctly, else 0 is best choice.
    kwargs_cf = dict(levels=lvls, cmap=cmap, nchunk=nchunk, extend=extend if (extend is not None) else ('max' if lvls[0]<1e-10 else 'both'))
    kwargs_cb = dict(ticks=lvls[::cbtickintvl], fraction=cbfraction, aspect=cbaspect, orientation=cborientation, pad=cbpad)
    hodf, hcb = plotS2field(ax, F, lat, lon, kwargs_cf=kwargs_cf, showcb=showcb, kwargs_cb=kwargs_cb, showgl=showgl, kwargs_gl=kwargs_gl)
    #ax.set_facecolor(color_bad) # Set different color for bad (masked) values (default white)
    
    ### Adjust colorbar
    if showcb:
        hcb.set_label(cblabel, labelpad=cblabelpad)
        cbax = hcb.ax.xaxis if cborientation == 'horizontal' else hcb.ax.yaxis
        cbax.set_ticks(lvls, minor=True)
        cbax.set_major_formatter(mticker.FuncFormatter(lvlfmt))
        
    ### Return handles
    return hodf, hcb


def plotcoordaxes(ax, geo, axislabels='xi', color=c_dred, fontsize=None, negaxes=True):

    """
    Plot axis directions (labels)
    """

    if isinstance(axislabels, str):
        if axislabels   == 'xi':      lbls = ['$x$','$y$','$z$']
        elif axislabels == 'vuxi':    lbls = [r'$\vu{x}$',r'$\vu{y}$',r'$\vu{z}$']
        elif axislabels == 'vuei':    lbls = [r'$\vu{e}_1$',r'$\vu{e}_2$',r'$\vu{e}_3$']
        elif axislabels == 'vmi':     lbls = [r'$\vb{m}_1$',r'$\vb{m}_2$',r'$\vb{m}_3$']
        elif axislabels == 'vunt':    lbls = [r'$\vu{t}$',r'$\vu{n}$',r'$\vu{z}$']
        else: raise ValueError('plotting.plotcoordinateaxes(): Note sure what to do with passed axislabels.')
    elif isinstance(axislabels, list) and len(axislabels) == 3:
        lbls = axislabels
    else:
        raise ValueError('plotting.plotcoordinateaxes(): Note sure what to do with passed axislabels.')
    
    kwargs = dict(ha='center', va='center', transform=geo, color=color)
    if fontsize is not None: kwargs['fontsize'] = fontsize

    if isvisible(ax, 0,  0): ax.text(0,  0, lbls[0], **kwargs)
    if isvisible(ax, 90, 0): ax.text(90, 0, lbls[1], **kwargs)
    if isvisible(ax, 0, 90): ax.text(0, 90, lbls[2], **kwargs)
            
    if negaxes:
        dphi = 180
        if isvisible(ax, dphi+0,  0): ax.text(dphi+0,  0, r'$-%s'%lbls[0][1:], **kwargs)
        if isvisible(ax, dphi+90, 0): ax.text(dphi+90, 0, r'$-%s'%lbls[1][1:], **kwargs)
            
            
def plotmi(ax, mi, geo, marker='.', ms=9, markeredgewidth=1.0, colors=(c_dred,), markeredgecolor=(None,), **kwargs):

    """
    Plot symmetry axes m_i
    """

    kwargs_default = dict(marker=marker, ms=ms, markeredgewidth=markeredgewidth, transform=geo)
    for kk in range(3):
        c_   = colors[kk] if len(colors)>1 else colors[0]
        mec_ = markeredgecolor[kk] if len(markeredgecolor)>1 else markeredgecolor[0] 
        kw_color = dict(markerfacecolor=c_, markeredgecolor=c_ if mec_ is None else mec_)
        plotS2point(ax, +mi[kk], **kwargs_default, **kw_color, **kwargs)
        plotS2point(ax, -mi[kk], **kwargs_default, **kw_color, **kwargs)
            

def discretize(nlm, lm, latres=50, lonres=2*50):

    """
    Sample distribution on equispaced lat--lon grid
    """

    (colat,lat,lon, vcolat,vlon) = S2grid(latres, lonres)

    nlmlen_from_nlm = len(nlm)
    nlmlen_from_lm = lm.shape[1]
    if nlmlen_from_nlm != nlmlen_from_lm: 
        nlmlen = np.amin([nlmlen_from_nlm,nlmlen_from_lm]) # pick smallest common range and continue (this is probably what the user wants)
        # ignore warning
        #warnstr = 'plotting.discretize(): dimensions of nlm (%i) and lm (%i) do not match, setting nlm_len=%i'%(nlmlen_from_nlm, nlmlen_from_lm, nlmlen)
        #warnings.warn(warnstr)
    else:
        nlmlen = nlmlen_from_nlm
        
    F = np.real(np.sum([ nlm[ii]*sph_harm_y(lm[0][ii], lm[1][ii], colat, lon) for ii in np.arange(nlmlen) ], axis=0))

    return (F, lat, lon)
    
def S2grid(latres, lonres):
    ### Helper
    vcolat = np.linspace(0,   np.pi, latres) # vector
    vlon   = np.linspace(0, 2*np.pi, lonres) # vector
    lon, colat = np.meshgrid(vlon, vcolat) # gridded (matrix)
    lat = np.pi/2-colat
    return (colat,lat,lon, vcolat,vlon)
    
def isvisible(ax, lon, lat):
    ### Helper
    scalar = np.ndim(lon) == 0 and np.ndim(lat) == 0
    lon, lat = np.broadcast_arrays(np.asarray(lon, dtype=float), np.asarray(lat, dtype=float))
    xyz = ax.projection.transform_points(ax.projection.as_geodetic(), lon.ravel(), lat.ravel())
    vis = (np.isfinite(xyz[:,0]) & np.isfinite(xyz[:,1])).reshape(lon.shape)
    return bool(vis) if scalar else vis
    ### OLD VERSION WITHOUT ARRAY SUPPORT
    #x, y = ax.projection.transform_point(lon, lat, ax.projection.as_geodetic())
    #return np.isfinite(x) and np.isfinite(y)

def plotS2point(ax, v, *args, **kwargs):

    """
    Plot point(s) on S2: wraps plt.plot()
    """

    lat, colat, lon = cart2sph(v, deg=True)
    vis = np.atleast_1d(isvisible(ax, lon, lat))
    if not vis.any(): return None
    lon, lat = np.atleast_1d(lon)[vis], np.atleast_1d(lat)[vis]
    return ax.plot(lon[np.newaxis], lat[np.newaxis], *args, **kwargs) # 1xN => each point is its own Line2D (no connecting lines)
    ### OLD VERSION WITHOUT ARRAY SUPPORT
    #lat, colat, lon = cart2sph(v, deg=True); 
    #return ax.plot([lon],[lat], *args, **kwargs) if isvisible(ax, lon, lat) else None    
    
def plotS2text(ax, v, text, *args, **kwargs):

    """
    Plot text on S2: wraps plt.text()
    """

    lat, colat, lon = cart2sph(v, deg=True); 
    return ax.text(lon, lat, text, ha='center', va='center', **kwargs) if isvisible(ax, lon, lat) else None


def getprojection(rotation=45, inclination=45):

    """
    Create orthographic projection class for above plotting
    """

    geo = ccrs.Geodetic()
    colatitude = 90-inclination
    prj = ccrs.Orthographic(rotation, colatitude)

    return geo, prj
    
    
def setfont_tex(fontfamily='serif', sansserif=['Times'], fontsize=fontsize_default, texfont='tx'):

    """
    Set latex-style fonts for math etc.
    """

    rc('font',**{'family':fontfamily, 'sans-serif':sansserif, 'size':fontsize})
    rc('text', usetex=True)
    texfontpackage = r'\usepackage{txfonts}'
    if texfont=='pazo': texfontpackage = r'\usepackage[sc]{mathpazo}'
    rcParams['text.latex.preamble'] = r'\usepackage{amsmath} \usepackage{amssymb} \usepackage{physics} %s \usepackage{siunitx} \DeclareSIUnit\year{a}'%(texfontpackage)
    return fontsize
    
 
def panellabel(ax, loc, txt, frameon=True, alpha=1.0, fontsize=fontsize_default, pad=0.3, ma='none', bbox=None, zorder=None):

    """
    Set panel label
    """

    at = AnchoredText(txt, loc=loc, prop=dict(size=fontsize), frameon=frameon, pad=pad, bbox_to_anchor=bbox, bbox_transform=ax.transAxes)
    at.patch.set_linewidth(0.7)
    ax.add_artist(at)
    

def mtexcmap():

    """
    MTEX-like colormap
    """
    
    sampled_colors = np.array([
    #    [1.000, 1.000, 1.000],
        [0.584, 0.000, 0.000],
        [0.890, 0.000, 0.000],
        [1.000, 0.153, 0.000],
        [1.000, 0.435, 0.000],
        [1.000, 0.718, 0.000],
        [0.902, 1.000, 0.000],
        [0.620, 1.000, 0.000],
        [0.341, 1.000, 0.000],
        [0.059, 1.000, 0.000],
        [0.000, 1.000, 0.224],
        [0.000, 1.000, 0.506],
        [0.000, 1.000, 0.788],
        [0.000, 0.847, 1.000],
        [0.000, 0.565, 1.000],
        [0.000, 0.282, 1.000],
        [0.000, 0.000, 1.000],
        [0.235, 0.235, 1.000],
        [0.471, 0.471, 1.000],
        [0.706, 0.706, 1.000],
        [0.941, 0.941, 1.000]
    ])    
    sampled_positions = np.linspace(0, 1, len(sampled_colors)) # Generate equally spaced positions from 0..1
    mtex_cmap = LinearSegmentedColormap.from_list("mtex_like", list(zip(sampled_positions, np.flipud(sampled_colors))))
    return mtex_cmap
    

def plotODFinset(ax,fig,prj, nlm,lm, arrang,arrlen,pad,anchor, W,H, title='', fstitle=12, ytitle=None, nchunk=None, \
                    pad0mul=0, cmap='Greys', lvlset='iso-up', showcb=True, carr=c_vdgray, lwarr=1.5, arrscale=18):

    """
    Plot ODF as inset with arrow
    """
    
    arr = arrlen*np.array([np.cos(np.deg2rad(arrang)),np.sin(np.deg2rad(arrang))])
    darr = pad*arr

    n20, n40 = np.real(nlm[sfconst.I20]/nlm[0]), np.real(nlm[sfconst.I40]/nlm[0])
    xy0 = (n20+darr[0], n40+darr[1]) # arrow start
    xy1 = (n20+arr[0], n40+arr[1]) # arrow tip

    darr0 = pad*pad0mul*arr
    axpos0 = (n20+arr[0]+darr[0]+darr0[0], n40+arr[1]+darr[1]+darr0[1]) # arrow tip
    trans = ax.transData.transform(axpos0)
    trans = fig.transFigure.inverted().transform(trans)
    
    axpos = [trans[0]-W/2, trans[1]-H/2, W,H]
    if anchor == 'N': axpos[1] += -H/2
    if anchor == 'S': axpos[1] += +H/2
    if anchor == 'E': axpos[0] += -W/2
    if anchor == 'W': axpos[0] += +W/2
    
    axin = plt.axes(axpos, projection=prj)
    axin.set_global()
    
    ### Plot arrow to ODF state
#    sc = np.diff(ylims)/np.diff(xlims)
    arrowprops = dict(arrowstyle="-|>", mutation_scale=arrscale, connectionstyle="arc3", linewidth=lwarr, edgecolor=carr, facecolor=carr)
    ax.annotate("", xy=xy0, xycoords='data', xytext=xy1, textcoords='data', zorder=20, arrowprops=arrowprops)

    ### Plot ODF    
    plotODF(nlm, lm, axin, lvlset=lvlset, cmap=cmap, showcb=showcb, nchunk=nchunk)
    axin.set_title(title, fontsize=fstitle, multialignment='center', y=ytitle)
    
    return axin
    

def plotFSE(ax, center, eigenvectors, eigenvalues, N=50, lw=0.5, ls='-', c='tab:green', scale=0.05):

    """
    Plot finite strain ellipse (FSE)
    """

    theta = np.linspace(0, 2*np.pi, N)
    eigenvectors = eigenvectors.T
#    eigenvectors = eigenvectors.T # ei[i,xyz] -> ei[xyz,i]
    a = scale*np.sqrt(1/eigenvalues[0])
    b = scale*np.sqrt(1/eigenvalues[1])
    ellipse_points = a * np.cos(theta)[:, np.newaxis] * eigenvectors[:, 0] + b * np.sin(theta)[:, np.newaxis] * eigenvectors[:, 1]
    rotated_points = ellipse_points # Shift by center
    ax.plot(center[0] + rotated_points[:, 0], center[1] + rotated_points[:, 1],  lw=lw, ls=ls, c=c)
    
    
def plotparcel(ax, F, scale=1, axscale=1, elev=20, azim=35, \
                lw=1, facecolor='k', edgecolor='0.10', alphamul=1,  \
                axislabels=True, colorax='k', fonttex=False, fontsize=fontsize_default, \
                drawinit=True, colorinit=c_dred, lwinit=1, posinit0=[0,0,0] \
                ):

    """
    Plot 3D parcel subject to deformation gradient F
    """

    ax.view_init(elev, 3*90-azim)
    
    ### Define vertices
    
    p_top   = np.array([ [0,0,1], [1,0,1], [1,1,1], [0,1,1] ]) * scale
    p_bot   = np.array([ [0,0,0], [1,0,0], [1,1,0], [0,1,0] ]) * scale
    p_left  = np.array([ [0,0,0], [0,0,1], [0,1,1], [0,1,0] ]) * scale
    p_right = np.array([ [1,0,0], [1,0,1], [1,1,1], [1,1,0] ]) * scale
    p_back  = np.array([ [0,1,0], [1,1,0], [1,1,1], [0,1,1] ]) * scale
    p_front = np.array([ [0,0,0], [1,0,0], [1,0,1], [0,0,1] ]) * scale

    ### Plot parcel sides
    
    args = (lw, '-', facecolor, edgecolor)
    at, ab, ah = 0.025*alphamul, 0.10*alphamul, 0.10*alphamul
    _plotparcel_side(ax, p_top,   F, at, *args)
    _plotparcel_side(ax, p_bot,   F, ab, *args)
    _plotparcel_side(ax, p_front, F, ah, *args)
    _plotparcel_side(ax, p_left,  F, ah, *args)
    _plotparcel_side(ax, p_back,  F, ah, *args)
    _plotparcel_side(ax, p_right, F, ah, *args)

    ### Plot initial geometry

    s = scale # shorthand
    x0,y0,z0 = [i0*s for i0 in posinit0] # unpack
    if drawinit:
        kwargs = dict(ls='--', lw=lwinit, c=colorinit, zorder=10, clip_on=False)
        points = ([0,0], [0,1*s], [1*s,1*s], [1*s,0])
        for p in points: ax.plot([x0+p[0]]*2, [y0+p[1]]*2, [z0,z0+s*1], **kwargs)
        for p in points: ax.plot([x0,x0+s*1], [y0+p[0]]*2, [z0+p[1]]*2, **kwargs)
        for p in points: ax.plot([x0+p[0]]*2, [y0,y0+s*1], [z0+p[1]]*2, **kwargs)

    ### Axes 

    onespan = np.array([0,1])    
    ax.set_xlim(axscale*onespan) 
    ax.set_ylim(axscale*onespan)
    ax.set_zlim(axscale*onespan)
   
    ### x,y,z axes

    if axislabels:
        one = 0.5*scale*onespan
        kwargs = dict(color=colorax, fontsize=fontsize, va='center', ha='center', zorder=10)
        if fonttex: xilbl = [r"$\vu{x}$", r"$\vu{y}$", r"$\vu{z}$"]
        else:       xilbl = [r"$\bf{x}$", r"$\bf{y}$", r"$\bf{z}$"]
        ax.text(x0+one.max() , y0, z0, xilbl[0], **kwargs)
        ax.text(x0, y0+one.max(), z0,  xilbl[1], **kwargs)
        ax.text(x0, y0, z0+one.max() , xilbl[2], **kwargs)

    ### Debug 
    
    if 0:
        args = (np.linspace(0,1,3),)
        ax.set_xticks(*args); 
        ax.set_yticks(*args); 
        ax.set_zticks(*args)
    else:
        ax.set_axis_off() # hide all parts of axes  
   

def _plotparcel_side(ax, pi, F, alpha, lw, ls, facecolor, edgecolor, zorder=5):

    qi = np.array([ np.matmul(F, pi[ii,]) for ii in range(4) ])
    x,y,z = qi[:,0],qi[:,1],qi[:,2]
    verts = np.array([list(zip(x,y,z))])
    coll = Poly3DCollection(verts)
    coll.set_edgecolor(edgecolor)
    coll.set_facecolor(facecolor)
    coll.set_linewidth(lw)
    coll.set_linestyle(ls)
    coll.set_alpha(alpha)
    coll.set_clip_on(False)
    coll.set_zorder(zorder)
    ax.add_collection3d(coll)
    
    
### Vector Spherical Harmonic (VSH) expansion series    


def plotQlm(ax, l,m, \
        lvls=np.arange(0, 0.5+0.01, 0.1), arrscale=4, cbtickintvl=2, cbaspect=9, cmap='RdPu'
    ):

    if l!=1: raise ValueError('Only l=1 is supported')

    ulm, hlm = np.zeros(sfconst.L4len, dtype=np.complex64), np.zeros(sfconst.L1len, dtype=np.complex64)

    IL0 = sfconst.L1rng[1] # m=0 index
    if m==0:
        clbl=r'$\norm*{\vb{Q}_1^0}$'
        hlm[IL0] = 1
    else:
        clbl=r'$\norm*{\frac{1}{\sqrt{2}}\vb{Q}_{1}^{%i} + \text{c.c.}}$'%(m)
        a = 1/np.sqrt(2) * np.exp(1j*np.deg2rad(0))
        hlm[IL0+abs(m)] = a
        hlm[IL0-abs(m)] = a if (m%2 == 0) else -np.conj(a)

    kwplot=dict(lvls=lvls, arrscale=arrscale, cbtickintvl=cbtickintvl, cbaspect=cbaspect, cmap=cmap)    
    # negative sign of coefficients is because Plm and Qlm coefficients are plm=-ulm, qlm=-hlm 
    plotcdot(ax, -ulm, -hlm, cblabel=clbl, **kwplot)
    
    
def plotPlm(ax, l,m, \
        lvls=np.arange(0, 1+0.01, 0.25), arrscale=7.5, cbtickintvl=2, cbaspect=9, cmap='GnBu'
    ):

    if not(l==2 or l==4): raise ValueError('Only l=2,4 are supported')

    ulm, hlm = np.zeros(sfconst.L4len, dtype=np.complex64), np.zeros(sfconst.L1len, dtype=np.complex64)

    IL0 = sfconst.IL0[l] # m=0 index
    if m==0:
        clbl=r'$\norm*{\vb{P}_{%i}^0}$'%(l)
        ulm[IL0] = 1
    else:
        clbl=r'$\norm*{\frac{1}{\sqrt{2}}\vb{P}_{%i}^{%i} + \text{c.c.}}$'%(l,m)
        a = 1/np.sqrt(2) * np.exp(1j*np.deg2rad(0))
        ulm[IL0+abs(m)] = a
        ulm[IL0-abs(m)] = a if (m%2 == 0) else -np.conj(a)

    kwplot=dict(lvls=lvls, arrscale=arrscale, cbtickintvl=cbtickintvl, cbaspect=cbaspect, cmap=cmap)    
    # negative sign of coefficients is because Plm and Qlm coefficients are plm=-ulm, qlm=-hlm 
    plotcdot(ax, -ulm, -hlm, cblabel=clbl, **kwplot)
    
    
def plotcdot(ax, ulm, hlm, \
        showcb=True, showgl=True, # options/flags \
        norm=None, resmul=10, lresmul=1, nchunk=None, # general \
        cmap='YlOrBr', lvls=np.arange(0, 0.8+0.01, 0.2), # colormap and lvls \ 
        cbfraction=0.075, cbaspect=9, cborientation='horizontal', cbpad=0.1, cblabel=r'$\norm{\vb{\dot{c}}}/\norm{\grad\vb{u}}$', cblabelpad=None, cbtickintvl=2, extend=None, # colorbar \
        title=None, titlepad=10, \
        kwargs_gl=kwargs_gl_default, # grid lines \
        arrscale=7.5, arrwidth=0.016, arrcolor='k', \
        transform=ccrs.PlateCarree() \
    ):
    
    """
    Plot c-axis velocity field, expanded in terms of a vector spherical harmonic (VSH) series

    The c-axis velocity is dc/dt = -grad(U) - c x grad(H), where grad is the angular gradient on S^2, and:
    ::  U = sum_{l,m} u_l^m Y_l^m (gradient flow) 
    ::  H = sum_{l,m} h_l^m Y_l^m (streamline flow)
    """
    
    if len(hlm) != sfconst.L1len: 
        raise ValueError('plot_cdot(): hlm should have length corresponding to lmax=1')
    
    if not (len(ulm) == sfconst.L2len or len(ulm) == sfconst.L4len): 
        raise ValueError('plot_cdot(): ulm should have length corresponding to lmax=2 or lmax=4')
    
    ### Setup grid 
    
    latres = 10*resmul
    lonres = 20*resmul
    
    # High-res for contours
    (colat,lat,lon, vcolat,vlon) = S2grid(latres, lonres)
        
    # Low-res for quiver (arrows)
    dlat0 = np.deg2rad(30)
    vcolat2 = np.linspace(dlat0, np.pi-dlat0, 6*lresmul)
    lon2, colat2 = [], []
    for cl in vcolat2:
        N_lon = int(20*lresmul*np.sin(cl))
        lon2_new = [2*np.pi*ii/N_lon for ii in range(N_lon)]
        lon2 += lon2_new
        colat2 = colat2 + [cl,]*len(lon2_new)
    lon2, colat2 = np.array(lon2), np.array(colat2)
    lat2 = np.pi/2-colat2

    ### Sample field

    lP, mP = sfconst.lm[0,:],  sfconst.lm[1,:]
    lQ, mQ = sfconst.lmQ[0,:], sfconst.lmQ[1,:]
    
    F_P = np.array([ -ui*sph_harm_P(lP[ii], mP[ii], colat, lon) for ii, ui in enumerate(ulm) ])
    F_Q = np.array([ -hi*sph_harm_Q(lQ[ii], mQ[ii], colat, lon) for ii, hi in enumerate(hlm) ])
    F_high = np.real(np.sum(F_P, axis=0) + np.sum(F_Q, axis=0))

    F_P = np.array([ -ui*sph_harm_P(lP[ii], mP[ii], colat2, lon2) for ii, ui in enumerate(ulm) ])
    F_Q = np.array([ -hi*sph_harm_Q(lQ[ii], mQ[ii], colat2, lon2) for ii, hi in enumerate(hlm) ])
    F_low = np.real(np.sum(F_P, axis=0) + np.sum(F_Q, axis=0))

    ### Plot magnitude 

    mag = np.sqrt(F_high[0]*np.conjugate(F_high[0]) + F_high[1]*np.conjugate(F_high[1]))
    mag = np.real(mag)

    if norm is not None: mag /= norm

    kwargs_cf = dict(levels=lvls, cmap=cmap, nchunk=nchunk, extend=extend if (extend is not None) else ('max' if lvls[0]<1e-10 else 'both'))
    kwargs_cb = dict(ticks=lvls[::cbtickintvl], fraction=cbfraction, aspect=cbaspect, orientation=cborientation, pad=cbpad)
    h, hcb = plotS2field(ax, mag, lat, lon, \
        kwargs_cf=kwargs_cf, showcb=showcb, kwargs_cb=kwargs_cb, showgl=showgl, kwargs_gl=kwargs_gl)

    ### Plot vector arrows

    x, y = np.rad2deg(lon2), np.rad2deg(lat2)
    F_low = np.real(F_low)
    vx, vy = F_low[1], -F_low[0]
    QV1 = ax.quiver(x,y , vx,vy, transform=transform, scale=arrscale, color=arrcolor, width=arrwidth)

    ### Adjust colorbar
    
    if showcb:
        hcb.set_label(cblabel, labelpad=cblabelpad)
        cbax = hcb.ax.xaxis if cborientation == 'horizontal' else hcb.ax.yaxis
        cbax.set_ticks(lvls, minor=True)
#        cbax.set_major_formatter(mticker.FuncFormatter(lvlfmt))
        
    if title is not None: ax.set_title(title, pad=titlepad)
        
    ### Return handles
    
    return h, hcb, QV1


def sph_harm_P(l,m, colat,lon, dtype=np.complex128):
    ### Vector spherical harmonic P_l^m = grad(Y_l^m)
    zero = 0*colat
    c, s   = np.cos(colat),    np.sin(colat)
    c2, s2 = np.power(c,2), np.power(s,2)
    if l==2:
        a0 = -3/2*np.sqrt(5/np.pi)
        a1 = -np.sqrt(15/(8*np.pi))
        a2 = -a1
        if abs(m)==0: P = a0 * np.exp(0j*lon) * np.array([s*c,   zero], dtype=dtype)
        if abs(m)==1: P = a1 * np.exp(1j*lon) * np.array([c2-s2, 1j*c], dtype=dtype)
        if abs(m)==2: P = a2 * np.exp(2j*lon) * np.array([s*c,   1j*s], dtype=dtype)
    elif l==4:
        s3, c4 = np.power(s,3), np.power(c,4)
        b0 = -15/(4*np.sqrt(np.pi))
        b1 = -(3/8)*np.sqrt(5/np.pi)
        b2 = +(3/4)*np.sqrt(5/(2*np.pi))
        b3 = -(3/8)*np.sqrt(35/np.pi)
        b4 = +(3/4)*np.sqrt(35/(2*np.pi))
        if abs(m)==0: P = b0 * np.exp(0j*lon) * np.array([s*c*(7*c2-3),   zero],          dtype=dtype)
        if abs(m)==1: P = b1 * np.exp(1j*lon) * np.array([28*c4-27*c2+3,  1j*c*(7*c2-3)], dtype=dtype)
        if abs(m)==2: P = b2 * np.exp(2j*lon) * np.array([2*s*c*(7*c2-4), 1j*s*(7*c2-1)], dtype=dtype)
        if abs(m)==3: P = b3 * np.exp(3j*lon) * np.array([s2*(4*c2-1),    1j*3*s2*c],     dtype=dtype)
        if abs(m)==4: P = b4 * np.exp(4j*lon) * np.array([s3*c,           1j*s3],         dtype=dtype)
    else:
        P = np.array([zero, zero], dtype=dtype) # l not supported, set P to zero
    return P if m>=0 else (-1)**(abs(m))*np.conjugate(P)
    

def sph_harm_Q(l,m, colat,lon, dtype=np.complex128):
    ### Vector spherical harmonic Q_l^m = r \cross grad(Y_l^m) 
    c, s, zero = np.cos(colat), np.sin(colat), 0*colat
    if l==1:
        a0 = -np.sqrt(3/(4*np.pi))
        a1 = +np.sqrt(3/(8*np.pi))
        if abs(m)==0: Q = a0 * np.exp(0j*lon) * np.array([zero, s], dtype=dtype)
        if abs(m)==1: Q = a1 * np.exp(1j*lon) * np.array([zero+1j, -c], dtype=dtype)
    else:
        Q = np.array([zero, zero], dtype=dtype) # l not supported, set Q to zero
    return Q if m>=0 else (-1)**(abs(m))*np.conjugate(Q)


