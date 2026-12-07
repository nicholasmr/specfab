# N. M. Rathmann <rathmann@nbi.ku.dk>, 2026-

"""
Validation of the reduced form (rnlm) of the state vector (nlm) and of the reduced fabric dynamics:

    T1  nlm <-> rnlm conversions   nlm_to_rnlm(nlm) = m>=0 entries of nlm, rnlm_to_nlm(nlm_to_rnlm(nlm)) = nlm
    T2  reduced operator           rnlm_to_nlm(d/dt rnlm) = matmul(M,nlm), where d/dt rnlm is given by Mrr,Mri,Mir,Mii = reduce_M(M)
    T3  time integration           nlm(t_end) = rnlm_to_nlm(rnlm(t_end)), integrating both from isotropy

Random states are real-valued ODFs, n_l^{-m} = (-1)^m conj(n_l^m), constructed independently of the routines tested.
"""

import sys
import numpy as np
from scipy.integrate import solve_ivp
from specfabpy import reducedrep as rrep, state, constants, moments, dynamics

LMAX     = 20  # T1 truncations L = 0,2,...,LMAX
NSAMPLES = 20  # T1-T2 random states per L
L        = 12  # T2-T3 truncation
TEND     = 2.0 # T3 integration time (strain-rate magnitude is order one)

TOL_DOUBLE = 1e-12 # passed to double precision
TOL_SINGLE = 1e-6  # passed to single precision; failed above this

rng = np.random.default_rng(1234)

#----------------------
# Random states and kinematics
#----------------------

def nlm_rand(L):
    """
    Random nlm of a real-valued ODF: n_l^{-m} = (-1)^m conj(n_l^m)
    """
    m = constants.lm[1,:constants.nlm_lenvec[L]]
    nlm = rng.normal(size=len(m)) + 1j*rng.normal(size=len(m))*(m != 0)
    I = np.flatnonzero(m < 0)
    nlm[I] = (-1.0)**m[I] * np.conj(nlm[I-2*m[I]]) # n_l^{+|m|} sits 2|m| entries after n_l^{-|m|}
    return nlm

ugrad = np.array([[0.5,0.3,0.8], [-0.2,0.1,0.4], [0.1,-0.6,-0.6]]) # general traceless 3D velocity gradient
D, W = (ugrad+ugrad.T)/2, (ugrad-ugrad.T)/2 # strain rate, spin

Mfun = {
    'LROT': lambda nlm: dynamics.M_LROT(nlm, D,W, 1),
    'DDRX': lambda nlm: dynamics.M_DDRX(nlm, D),
}

#----------------------
# Helpers
#----------------------

GREEN, ORANGE, RED, RESET = '\033[38;5;28m', '\033[38;5;166m', '\033[38;5;124m', '\033[0m' # dark green, dark orange, dark red

def maxerr(a, b): return np.amax(np.abs(np.asarray(a) - np.asarray(b)))

def color(e): return GREEN if e < TOL_DOUBLE else (ORANGE if e < TOL_SINGLE else RED)

def report(name, errs):
    """
    Print errors for each case, each colored by precision, followed by the status of the largest error
    """
    emax = max(errs.values())
    status = 'passed (double)' if emax < TOL_DOUBLE else ('passed (single)' if emax < TOL_SINGLE else 'FAILED')
    vals = ' / '.join('%s%s: %.1e%s'%(color(e), lbl, e, RESET) for lbl,e in errs.items())
    print('  %-28s %s / %s%s%s'%(name, vals, color(emax), status, RESET))
    return emax < TOL_SINGLE

def drdt(Mk, rnlm):
    """
    d/dt rnlm given the reduced matrices Mk = (Mrr,Mri,Mir,Mii)
    """
    Mrr,Mri,Mir,Mii = Mk
    x, y = np.real(rnlm), np.imag(rnlm)
    return (Mrr@x + Mri@y) + 1j*(Mir@x + Mii@y)

#----------------------
# T1: conversions
#----------------------

allok = True
print('\nReduced form validation')

e = {'nlm->rnlm': 0.0, 'nlm->rnlm->nlm': 0.0}
for L_ in range(0, LMAX+1, 2):
    n, r = constants.nlm_lenvec[L_], rrep.rnlm_lenvec[L_]
    for _ in range(NSAMPLES):
        nlm = nlm_rand(L_)
        rnlm = rrep.nlm_to_rnlm(nlm, r)
        e['nlm->rnlm']      = max(e['nlm->rnlm'],      maxerr(rnlm, nlm[constants.lm[1,:n] >= 0]))
        e['nlm->rnlm->nlm'] = max(e['nlm->rnlm->nlm'], maxerr(rrep.rnlm_to_nlm(rnlm, n), nlm))
allok &= report('T1 conversions, L<=%i'%(LMAX), e)

#----------------------
# T2: reduced operator
#----------------------

nlm_len  = constants.nlm_lenvec[L]
rnlm_len = rrep.rnlm_lenvec[L]

e = {k: 0.0 for k in Mfun}
for _ in range(NSAMPLES):
    nlm  = nlm_rand(L)
    rnlm = rrep.nlm_to_rnlm(nlm, rnlm_len)
    for k,M in Mfun.items():
        Mk        = M(nlm)   # full matrix, d/dt nlm = Mk @ nlm
        dnlm      = Mk @ nlm # full d/dt nlm
        Mred      = rrep.reduce_M(Mk, rnlm_len)      # reduced matrices (Mrr,Mri,Mir,Mii)
        drnlm     = drdt(Mred, rnlm)                 # reduced d/dt rnlm
        dnlm_rrep = rrep.rnlm_to_nlm(drnlm, nlm_len) # reduced d/dt rnlm in full form
        e[k] = max(e[k], maxerr(dnlm_rrep, dnlm))
allok &= report('T2 reduced operator, L=%i'%(L), e)

#----------------------
# T3: time integration from isotropy
#----------------------

def integrate(f, y0): return solve_ivp(lambda t,y: f(y), (0,TEND), y0, method='RK45', rtol=1e-12, atol=1e-14).y[:,-1]

e, lam1 = {}, {}
for k,M in Mfun.items():
    nlm0     = state.nlm_iso(L)
    rnlm0    = rrep.nlm_to_rnlm(nlm0, rnlm_len)
    f_full   = lambda s: M(s)@s                                                            # full problem: d/dt nlm
    f_red    = lambda s: drdt(rrep.reduce_M(M(rrep.rnlm_to_nlm(s, nlm_len)), rnlm_len), s) # reduced problem: d/dt rnlm, with M evaluated at the full form of rnlm
    nlm      = integrate(f_full, nlm0)         # full state at t_end
    rnlm     = integrate(f_red, rnlm0)         # reduced state at t_end
    nlm_rrep = rrep.rnlm_to_nlm(rnlm, nlm_len) # reduced state at t_end in full form
    e[k]     = maxerr(nlm_rrep, nlm)
    lam1[k]  = np.amax(np.linalg.eigvalsh(moments.a2(nlm))) # largest a2 eigenvalue at t_end
allok &= report('T3 time integration', e)

print('\n  Fabric at t_end (largest a2 eigenvalue): %s'%(' / '.join('%s: %.2f'%(k,v) for k,v in lam1.items())))
print('\n%s%s%s (double precision < %.0e, single precision < %.0e)'%(GREEN if allok else RED, 'ALL TESTS PASSED' if allok else 'SOME TESTS FAILED', RESET, TOL_DOUBLE, TOL_SINGLE))
sys.exit(0 if allok else 1)
