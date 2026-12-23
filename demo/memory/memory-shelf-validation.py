"""
Validation of the steady SSA fabric memory solver for an idealized confined ice shelf of length L and half width W with no-slip walls:

    u = U*(1+x/L)*f(y),  v = 0,  f(y) = 1-(y/W)^(n+1),  0 <= x <= L,  0 <= y <= W (centerline at y = 0, wall at y = W)

Since v = 0, streamlines are straight (y = const), and the reference solutions are integrals along x:

    Damkohler number:  Da(x,y) = int_0^x epsE/(u*estar) dx'
        trunk centerline (y = 0):  confined extension with uniform estar, so that Da = ln(1+x/L)/estar (exact)
        shear margin (y = 0.75W):  integral evaluated by quadrature, with estar calculated pointwise by memory.adjstrain()
    Age:               A(x,y) = int_0^x 1/u dx' = L*ln(1+x/L)/(U*f(y))   (exact everywhere)

Saves memory-shelf-maps.png (estar and Da maps) and memory-shelf-comparison.png (FEM vs reference Da and age along the centerline and shear margin)
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from dolfin import *
from scipy.integrate import quad
from specfabpy.fenics.memory import Memory
from specfabpy import memory, state, utils
from specfabpy import plotting as sfplt

set_log_level(30)
ms2myr = Memory.ms2myr # m/s to m/yr
U, L, W, n = 300/ms2myr, 100e3, 50e3, 3 # inflow speed (m/s), shelf length (m), half width (m), flow-law exponent
T, Lt, nx, ny = -20, 10, 80, 40 # temperature (deg. C), spectral truncation, mesh resolution
ym = 0.75*W # shear margin

#----------------------
# FEM solution
#----------------------

mesh = RectangleMesh(Point(0,0), Point(L,W), nx, ny, 'crossed')
boundaries = MeshFunction('size_t', mesh, mesh.topology().dim()-1, 0)
CompiledSubDomain('near(x[0], 0) && on_boundary').mark(boundaries, 1) # inflow boundary (grounding line)
Q, V = FunctionSpace(mesh, 'CG', 1), VectorFunctionSpace(mesh, 'CG', 2)
u = interpolate(Expression(('U*(1+x[0]/L)*(1-pow(x[1]/W, n+1))', '0'), U=U, L=L, W=W, n=n, degree=4), V)
mem, problem, numerics = Memory(), dict(T=T, bcs=[(1,0)]), dict(L=Lt)
Da, estar, epsE = mem.solve_fem(mesh, boundaries, Q, u, problem, numerics)
age = mem.solve_age_fem(mesh, boundaries, Q, u, problem, numerics) # yr

#----------------------
# Reference solutions (see top)
#----------------------

Gamma0, Lambda0 = utils.Gamma0_Richards21(None, T), utils.Lambda0_Richards21(None, T)
f, df = (lambda y: 1-(y/W)**(n+1)), (lambda y: -(n+1)/W*(y/W)**n)

def estar_point(x, y):
    ug = np.zeros((3,3))
    ug[0::2,0::2] = [[U/L*f(y), U*(1+x/L)*df(y)], [0,0]] # horizontal (x,y) -> model plane (x,z), y vertical (as in Memory)
    ug[1,1] = -ug[0,0]
    D, Wm = (ug+ug.T)/2, (ug-ug.T)/2
    epsE = np.sqrt(np.sum(D*D)/2)
    return (memory.adjstrain(state.nlm_iso(Lt), D/epsE,Wm/epsE,D/epsE, 1,Gamma0,0,Lambda0, 1), epsE)

estar_c, _ = estar_point(0, 0)
Da_c = lambda x: np.log(1 + x/L)/estar_c # centerline: Da = ln(1+x/L)/estar (exact)
def Da_m(x): # margin: Da = int_0^x epsE/(u*estar) dx' (quadrature)
    rate = lambda xp: (lambda es, e: e/es/(U*(1+xp/L)*f(ym)))(*estar_point(xp, ym))
    return quad(rate, 0, x, epsabs=1e-8, epsrel=1e-8)[0]
age_ref = lambda x, y: L*np.log(1 + x/L)/(U*ms2myr*f(y)) # A = L*ln(1+x/L)/(U*f(y)) in yr (exact)

xr = np.linspace(0, L, 11) # reference points
lines = [(0, 'Centerline', Da_c(xr)), (ym, 'Margin', np.array([Da_m(x) for x in xr]))] # (y, label, reference Da)
for yy, lbl, Da_ref in lines:
    Da_fem, age_fem = np.array([[Da(Point(x, yy)), age(Point(x, yy))] for x in xr[1:]]).T
    print('%-10s Da:  max relative error = %.1e (Da = %.3f at x = L)'%(lbl, np.amax(np.abs(Da_fem/Da_ref[1:] - 1)), Da_ref[-1]))
    print('%-10s Age: max relative error = %.1e (A = %.0f yr at x = L)'%(lbl, np.amax(np.abs(age_fem/age_ref(xr[1:], yy) - 1)), age_ref(L, yy)))

#----------------------
# Figure 1: estar and Da maps
#----------------------

fs = sfplt.setfont_tex(fontsize=12, texfont='pazo')
coords, cells = mesh.coordinates(), mesh.cells()
xn, yn = coords[:,0]/L, coords[:,1]/W # normalized coordinates

fig, axs = plt.subplots(2, 1, figsize=(5.0, 4.9))
kw_lbl = dict(fontsize=fs, bbox=dict(fc='w', ec='none', pad=1.5, alpha=0.8), zorder=10)

for ax in axs: # axes in true proportions
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect(W/L)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1]); ax.set_yticks([0, 0.5, 1])
    ax.set_xlabel(r'$x/L$'); ax.set_ylabel(r'$y/W$')
    ax.text(0.98, 0.04, 'centerline', ha='right', va='bottom', **kw_lbl)
    ax.text(0.98, 0.96, 'wall', ha='right', va='top', **kw_lbl)
cax = lambda ax: ax.inset_axes([1.03, 0, 0.04, 1]) # colorbar axis of same height as panel

ax = axs[0]
lvls = np.arange(0.4, 1.0+1e-3, 0.05)
cs = ax.tricontourf(xn, yn, cells, estar.compute_vertex_values(mesh), levels=lvls, cmap='OrRd', extend='both')
fig.colorbar(cs, cax=cax(ax), ticks=lvls[::2]).set_label(r'$\epsilon_*$')
ax.set_title(r'\textit{(a) Adjustment strain}', loc='left', fontsize=fs+1)
ax.set_xlabel(''); ax.tick_params(labelbottom=False) # shared x-axis with (b)

ax = axs[1]
lvls = np.logspace(-1, 1, 17)
Dav = np.maximum(Da.compute_vertex_values(mesh), 1e-6) # Da = 0 on inflow boundary
cs = ax.tricontourf(xn, yn, cells, Dav, levels=lvls, norm=LogNorm(lvls[0], lvls[-1]), cmap='PRGn_r', extend='both')
ax.tricontour(xn, yn, cells, Dav, levels=[1], colors='0.35', linestyles=':', linewidths=1.6)
cb = fig.colorbar(cs, cax=cax(ax), ticks=[0.1, 0.3, 1, 3, 10])
cb.ax.set_yticklabels(['0.1','0.3','1','3','10']); cb.set_label(r'$\mathrm{Da}$')
ax.set_title(r'\textit{(b) Damk\"ohler number}', loc='left', fontsize=fs+1)

### Visual aid: inflow fabric remembered (Da < 1) upstream of the Da = 1 contour, forgotten (Da > 1) downstream

y0 = 0.3 # height of annotation
x1 = xn[np.argmin(np.abs(Dav-1) + 10*np.abs(yn-y0))] # Da = 1 crossing at y0 (approx.)
kw_arr = dict(arrowstyle='<|-', color='0.2', lw=1.2, shrinkA=0, shrinkB=0)
ax.annotate('', xy=(x1-0.02, y0), xytext=(x1-0.12, y0), arrowprops=kw_arr, zorder=10)
ax.annotate('', xy=(x1+0.02, y0), xytext=(x1+0.12, y0), arrowprops=kw_arr, zorder=10)
ax.text(x1-0.14, y0, 'Inflow fabric\nremembered', ha='right', va='center', ma='center', **kw_lbl)
ax.text(x1+0.14, y0, 'Inflow fabric\nforgotten', ha='left', va='center', ma='center', **kw_lbl)
ax.text(x1+0.015, y0+0.2, r'$\mathrm{Da}=1$', ha='left', va='center', color='0.2', fontsize=fs)

fig.tight_layout(h_pad=0.8)
fig.savefig('memory-shelf-maps.png', dpi=200, bbox_inches='tight')

#----------------------
# Figure 2: FEM vs reference along the centerline and shear margin
#----------------------

fig, axs = plt.subplots(1, 2, figsize=(8.0, 3.3))
xp = np.linspace(0, L, 201)
kw_line = [dict(ls='-', c='#1b7837', label=r'FEM, centerline ($y=0$)'), dict(ls='--', c='#762a83', label=r'FEM, shear margin ($y=0.75W$)')]

for ax, F, ylbl, title in [(axs[0], Da, r'$\mathrm{Da}$', r'(a) Damk\"ohler number'), (axs[1], age, r'Age (yr)', r'(b) Age')]:
    for (yy, _, Da_ref), kw in zip(lines, kw_line):
        ax.plot(xp/L, [F(Point(x, yy)) for x in xp], lw=1.5, **kw)
        ax.plot(xr/L, Da_ref if F is Da else age_ref(xr, yy), 'o', c=kw['c'], ms=5, mfc='none')
    ax.set_xlabel(r'$x/L$'); ax.set_ylabel(ylbl)
    ax.set_xlim(0, 1); ax.set_ylim(0, None)
    ax.set_title(r'\textit{%s}'%(title), loc='left', fontsize=fs+1)

axs[0].axhline(1, c='0.5', ls=':', lw=1)
axs[0].plot([], [], 'o', c='0.4', ms=5, mfc='none', label='Reference solution')

fig.tight_layout(w_pad=2)
fig.legend(*axs[0].get_legend_handles_labels(), frameon=False, fontsize=fs, loc='upper center', bbox_to_anchor=(0.5, 0.02), ncol=3, handlelength=1.8, columnspacing=1.5) # shared legend below panels
fig.savefig('memory-shelf-comparison.png', dpi=200, bbox_inches='tight')
print('Saved memory-shelf-maps.png and memory-shelf-comparison.png')
