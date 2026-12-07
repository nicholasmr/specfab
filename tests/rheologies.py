# N. M. Rathmann <rathmann@nbi.ku.dk>, 2026-

"""
Roundtrip validation of the forward (fwdrheo_*) and reverse (revrheo_*) viscoplastic rheologies:

    T1  isotropic                  rev(fwd(tau)) = tau,   fwd(rev(eps)) = eps
    T2  transversely isotropic     same, for a random symmetry axis m1 and enhancement factors Ei = (Emm,Emt)
    T3  orthotropic                same, for random symmetry axes m1,m2,m3 and enhancement factors Ei = (E11,E22,E33,E23,E13,E12)
    T4  orthotropic, Pettit        same as T3, with Pettit's hypothesis (fluidity is orientation independent)
    T5  orthotropic, Martin        same as T3, with Martin's hypothesis (viscosity is orientation independent)

For each flow exponent n, column "tau" is the largest relative error of rev(fwd(tau)) and column "eps" that of fwd(rev(eps)), over NSAMPLES random samples.
Random tau and eps are symmetric and traceless, and rheological parameters are drawn log-uniformly.
"""

import sys
import numpy as np
from specfabpy import viscoplastic as vp

NLIST    = (1, 3) # flow exponents
NSAMPLES = 100    # random samples per test and n

TOL_DOUBLE = 1e-12 # passed to double precision
TOL_SINGLE = 1e-6  # passed to single precision; failed above this

rng = np.random.default_rng(1234)

#----------------------
# Random samples
#----------------------

def logu(lo, hi, size=None): return 10**rng.uniform(np.log10(lo), np.log10(hi), size) # log-uniform on [lo,hi]

def sym():
    """
    Random symmetric and traceless 3x3 matrix
    """
    X = rng.normal(size=(3,3))
    X = (X + X.T)/2
    return X - np.trace(X)/3*np.eye(3)

def frame():
    """
    Random orthonormal frame (m1,m2,m3)
    """
    Q, _ = np.linalg.qr(rng.normal(size=(3,3)))
    return Q.T # rows are m1, m2, m3

def Ei_ortho(nexp):
    """
    Random orthotropic enhancement factors (E11,E22,E33,E23,E13,E12), where B_i = E_ii^(2/(nexp+1)) must fulfill the triangle inequality
    """
    while True:
        Ei = np.concatenate((logu(0.5,2, 3), logu(0.1,10, 3))) # longitudinal, shear
        B = Ei[:3]**(2/(nexp+1))
        if np.all(2*B < np.sum(B)): return Ei # B_i < B_j + B_k for all i

#----------------------
# Rheologies under test: (fwd, rev, random rheological parameters given n)
#----------------------

tests = {
    'T1 isotropic':              (vp.fwdrheo_iso,          vp.revrheo_iso,          lambda n: ()),
    'T2 transversely isotropic': (vp.fwdrheo_tiso,         vp.revrheo_tiso,         lambda n: (frame()[0], logu(0.1,10, 2))), # m1, Ei
    'T3 orthotropic':            (vp.fwdrheo_ortho,        vp.revrheo_ortho,        lambda n: (*frame(), Ei_ortho(n))),       # m1,m2,m3, Ei
    'T4 orthotropic, Pettit':    (vp.fwdrheo_ortho_Pettit, vp.revrheo_ortho_Pettit, lambda n: (*frame(), Ei_ortho(1))),       # Ei exponents use n=1
    'T5 orthotropic, Martin':    (vp.fwdrheo_ortho_Martin, vp.revrheo_ortho_Martin, lambda n: (*frame(), Ei_ortho(n))),
}

#----------------------
# Helpers
#----------------------

GREEN, ORANGE, RED, RESET = '\033[38;5;28m', '\033[38;5;166m', '\033[38;5;124m', '\033[0m' # dark green, dark orange, dark red

def relerr(a, b): return np.amax(np.abs(a - b))/np.amax(np.abs(b))

def color(e): return GREEN if e < TOL_DOUBLE else (ORANGE if e < TOL_SINGLE else RED)

def report(name, errs):
    """
    Print errors for each case, each colored by precision, followed by the status of the largest error
    """
    emax = max(errs.values())
    status = 'passed (double)' if emax < TOL_DOUBLE else ('passed (single)' if emax < TOL_SINGLE else 'FAILED')
    vals = '   '.join('%s%s: %.1e%s'%(color(e), lbl, e, RESET) for lbl,e in errs.items())
    print('  %-28s %s   %s%s%s'%(name, vals, color(emax), status, RESET))
    return emax < TOL_SINGLE

#----------------------
# Validation
#----------------------

allok = True
print('\nViscoplastic rheology roundtrips (%i random samples per test and n)'%(NSAMPLES))

for name, (fwd, rev, params) in tests.items():
    e = {}
    for n in NLIST:
        etau, eeps = 0.0, 0.0
        for _ in range(NSAMPLES):
            A, p = logu(0.1,10), params(n)           # flow-rate factor, rheological parameters
            tau, eps = sym(), sym()                  # random stress and strain rate
            tau_rt = rev(fwd(tau, A,n, *p), A,n, *p) # tau -> eps -> tau
            eps_rt = fwd(rev(eps, A,n, *p), A,n, *p) # eps -> tau -> eps
            etau = max(etau, relerr(tau_rt, tau))
            eeps = max(eeps, relerr(eps_rt, eps))
        e['n=%i tau'%(n)], e['n=%i eps'%(n)] = etau, eeps
    allok &= report(name, e)

print('\n%s%s%s (double precision < %.0e, single precision < %.0e)'%(GREEN if allok else RED, 'ALL TESTS PASSED' if allok else 'SOME TESTS FAILED', RESET, TOL_DOUBLE, TOL_SINGLE))
sys.exit(0 if allok else 1)
