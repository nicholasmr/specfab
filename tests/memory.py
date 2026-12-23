# N. M. Rathmann <rathmann@nbi.ku.dk>, 2026-

"""
Validation of the infinite-strain solution (ISS) and adjustment strain in memory.f90:

    T1  ISS fixed point     The full nonlinear fabric model vanishes at the ISS: |M(s*).s*| / |A.s*| = 0
    T2  ISS attractor       Time integration of the nonlinear model from an isotropic state converges to nlm_ISS()
    T3  exact solution      The renormalized linear solution exp(e*A).s0 / (sqrt(4*Pi)*[exp(e*A).s0]_1) solves the nonlinear model (a4 compared at e = 0.5,1,2)
    T4  adjustment strain   adjstrain() agrees with an independent reference using scipy's expm() and brentq() (a4-based R(e) = exp(-1))
    T5  array version       adjstrain_arr() reproduces adjstrain() node by node
    T6  invariance          adjstrain() of an isotropic start is invariant under rotation of (eps, omg, tau)
    T7  no departure        adjstrain() returns 0 if the initial state is the ISS

Each test is run for the three idealized regimes of Figure 1 (unconfined vertical compression, confined horizontal extension, horizontal shear),
a random SSA-type velocity gradient in the xz plane (y vertical), and NRAND random velocity gradients, at random temperatures with the Richards et al. (2021) rate factors, starting from an isotropic state and a
smoothed single maximum with a random axis. The tolerances of T4 and T6 are limited by the bisection tolerance of adjstrain() (1e-8).
The compression, extension, and SSA cases use the symmetric (real) reduced form, and the others the general reduced form, so that T6 also compares the two.

Errors are colored dark green if within double precision, dark orange if within single precision, and dark red if failed,
and each row ends with "passed (double)", "passed (single)", or "FAILED" according to its largest error.
"""

import sys
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from scipy.spatial.transform import Rotation
from specfabpy import memory, dynamics, state, moments, utils, constants as sfconst

L     = 10 # truncation
NRAND = 4  # random velocity gradients (in addition to the three idealized regimes)
iota, nu = 1, 1 # LROT and regularization multipliers

TOL_DOUBLE = 1e-12 # passed to double precision
TOL_SINGLE = 1e-6  # passed to single precision; failed above this

rng = np.random.default_rng(1234)

#----------------------
# Helpers
#----------------------

GREEN, ORANGE, RED, RESET = '\033[38;5;28m', '\033[38;5;166m', '\033[38;5;124m', '\033[0m' # dark green, dark orange, dark red

def color(e): return GREEN if e < TOL_DOUBLE else (ORANGE if e < TOL_SINGLE else RED)

def report(name, errs):
    """
    Print errors for each case, each colored by precision, followed by the status of the largest error
    """
    emax = max(errs.values())
    status = 'passed (double)' if emax < TOL_DOUBLE else ('passed (single)' if emax < TOL_SINGLE else 'FAILED')
    vals = '   '.join('%s%s: %.1e%s'%(color(e), lbl, e, RESET) for lbl,e in errs.items())
    print('  %-24s %s   %s%s%s'%(name, vals, color(emax), status, RESET))
    return emax < TOL_SINGLE

def kinematics(ugrad):
    """
    Strain rate and spin normalized by the effective strain rate; stress is taken coaxial to the strain rate (only its geometry matters)
    """
    D, W = (ugrad+ugrad.T)/2, (ugrad-ugrad.T)/2
    epsE = np.sqrt(np.einsum('ij,ij', D, D)/2)
    return (D/epsE, W/epsE, D/epsE)

def rand_ugrad():
    """
    Random traceless velocity gradient
    """
    X = rng.normal(size=(3,3))
    return X - np.trace(X)/3*np.eye(3)

def rate_factors(T): return (utils.Gamma0_Richards21(None, T), utils.Lambda0_Richards21(None, T))

lm, nlm_len = state.get_lm(L)
nlm_iso = state.nlm_iso(L)
lam1 = 0.9 # largest a2 eigenvalue of smoothed single maximum
kappa = -np.log((3*lam1-1)/2)/6 # rotational-diffusion smoothing of an ideal (delta) maximum
def nlm_smax(m): return state.nlm_ideal(m, 0, L) * np.exp(-kappa*lm[0]*(lm[0]+1))

def opA(D, W, tau, Gamma0, Lambda0):
    """
    State-independent operator A = M_LROT + Gamma0*M_DDRX_src + Lambda0*M_CDRX + nu*M_REG
    """
    return dynamics.M_LROT(nlm_iso, D,W, iota) + Gamma0*dynamics.M_DDRX_src(nlm_iso, tau) + Lambda0*dynamics.M_CDRX(nlm_iso) + nu*dynamics.M_REG(nlm_iso, D)

def nlin(s, D, W, tau, Gamma0, Lambda0):
    """
    Full (nonlinear) fabric model ds/de = M(s).s
    """
    return (dynamics.M_LROT(s, D,W, iota) + Gamma0*dynamics.M_DDRX(s, tau) + Lambda0*dynamics.M_CDRX(s) + nu*dynamics.M_REG(s, D)) @ s

def s_exact(e, A, s0):
    """
    Exact solution by matrix exponential (independent of the eigendecomposition used in memory.f90)
    """
    u = expm(e*A) @ s0
    return sfconst.snorm * u/u[0]

def estar_ref(A, s0):
    """
    Reference adjustment strain: march R(e) in steps of 0.01 to bracket the first e-folding, then refine with brentq()
    """
    P, sISS = expm(A), nlm_iso.astype(complex)
    for _ in range(200): sISS = sfconst.snorm * (P @ sISS)/(P @ sISS)[0] # ISS by renormalized unit-strain steps (avoids overflow), converged by e = 200
    a4_ISS = moments.a4(sISS)
    R0 = np.linalg.norm(moments.a4(s0) - a4_ISS)
    f = lambda e: np.linalg.norm(moments.a4(s_exact(e, A, s0)) - a4_ISS)/R0 - np.exp(-1)
    e = 0.0
    while f(e+0.01) > 0: e += 0.01
    return brentq(f, e, e+0.01, xtol=1e-12)

#----------------------
# Cases
#----------------------

ugrads = {'UC': np.diag([0.5,0.5,-1.0]), 'CE': np.diag([1.0,0,-1.0]), 'SS': np.array([[0,2.,0],[0,0,0],[0,0,0]])}
X = rng.normal(size=(3,3)); X[1,:] = X[:,1] = 0; X[1,1] = -X[0,0]-X[2,2]
ugrads['SSA'] = X # flow in the xz plane (y vertical)
ugrads.update({'rand%i'%(ii): rand_ugrad() for ii in range(NRAND)})
temps = {k: rng.uniform(-30, -5) for k in ugrads}

allok = True
print('\nInfinite-strain solution and adjustment strain validation (L = %i)'%(L))

#----------------------
# T1, T2, T3: ISS and exact solution
#----------------------

e1, e2, e3 = {}, {}, {}
for k, ugrad in ugrads.items():
    D, W, tau = kinematics(ugrad)
    Gamma0, Lambda0 = rate_factors(temps[k])
    A = opA(D, W, tau, Gamma0, Lambda0)
    sISS = memory.nlm_ISS(D,W,tau, iota,Gamma0,0,Lambda0, nu, L)

    # T1
    e1[k] = np.linalg.norm(nlin(sISS, D, W, tau, Gamma0, Lambda0))/np.linalg.norm(A @ sISS)

    # T2
    sol = solve_ivp(lambda t, s: nlin(s, D, W, tau, Gamma0, Lambda0), (0, 40), nlm_iso.astype(complex), method='DOP853', rtol=1e-12, atol=1e-14)
    e2[k] = np.linalg.norm(sol.y[:,-1] - sISS)/np.linalg.norm(sISS)

    # T3
    s0 = nlm_smax(Rotation.random(random_state=rng).apply([0,0,1]))
    es = [0.5, 1, 2]
    sol = solve_ivp(lambda t, s: nlin(s, D, W, tau, Gamma0, Lambda0), (0, es[-1]), s0.astype(complex), t_eval=es, method='DOP853', rtol=1e-12, atol=1e-14)
    e3[k] = max(np.linalg.norm(moments.a4(s_exact(e, A, s0)) - moments.a4(sol.y[:,ii]))/np.linalg.norm(moments.a4(sol.y[:,ii])) for ii,e in enumerate(es))

allok &= report('T1 ISS fixed point', e1)
allok &= report('T2 ISS attractor', e2)
allok &= report('T3 exact solution', e3)

#----------------------
# T4, T5, T6, T7: adjustment strain
#----------------------

e4, e5, e6, e7 = {}, {}, {}, {}
for k, ugrad in ugrads.items():
    D, W, tau = kinematics(ugrad)
    Gamma0, Lambda0 = rate_factors(temps[k])
    A = opA(D, W, tau, Gamma0, Lambda0)

    # T4
    s0s = (nlm_iso, nlm_smax(Rotation.random(random_state=rng).apply([0,0,1])))
    e4[k] = max(abs(memory.adjstrain(s0, D,W,tau, iota,Gamma0,0,Lambda0, nu) - estar_ref(A, s0)) for s0 in s0s)

    # T5
    Q = Rotation.random(3, random_state=rng).as_matrix()
    Dn, Wn, taun = [np.array([Qi @ X @ Qi.T for Qi in Q]) for X in (D, W, tau)] # three nodes with rotated kinematics
    est_arr = memory.adjstrain_arr(s0s[1], Dn,Wn,taun, iota,np.full(3,Gamma0),np.zeros(3),np.full(3,Lambda0), nu)
    est_one = [memory.adjstrain(s0s[1], Dn[ii],Wn[ii],taun[ii], iota,Gamma0,0,Lambda0, nu) for ii in range(3)]
    e5[k] = np.amax(np.abs(est_arr - est_one))

    # T6
    est = [memory.adjstrain(nlm_iso, Dn[ii],Wn[ii],taun[ii], iota,Gamma0,0,Lambda0, nu) for ii in range(3)]
    e6[k] = np.amax(np.abs(np.array(est) - memory.adjstrain(nlm_iso, D,W,tau, iota,Gamma0,0,Lambda0, nu)))

    # T7
    sISS = memory.nlm_ISS(D,W,tau, iota,Gamma0,0,Lambda0, nu, L)
    e7[k] = abs(memory.adjstrain(sISS, D,W,tau, iota,Gamma0,0,Lambda0, nu))

allok &= report('T4 adjustment strain', e4)
allok &= report('T5 array version', e5)
allok &= report('T6 invariance', e6)
allok &= report('T7 no departure', e7)

print('\n%s%s%s (double precision < %.0e, single precision < %.0e)'%(GREEN if allok else RED, 'ALL TESTS PASSED' if allok else 'SOME TESTS FAILED', RESET, TOL_DOUBLE, TOL_SINGLE))
sys.exit(0 if allok else 1)
