# N. M. Rathmann <rathmann@nbi.ku.dk>, 2026-

"""
Representation roundtrip validation for an ensemble of weighted c-axes (k=2,4,6,8):

    discrete ensemble (caxes, weights)  -->  structure tensors a_k = <c^k>  <-->  spectral expansion nlm

Tests (per ensemble and k; T3-T5 only for k=2,4,6 since there is no a8_to_nlm()):
    T1  caxes_to_ak(caxes)       vs  explicit weighted outer products (numpy)
    T2  ak(caxes_to_nlm)         vs  caxes_to_ak                       spectral -> tensorial
    T3  ak_to_nlm(caxes_to_ak)   vs  caxes_to_nlm (l<=k)               tensorial -> spectral
    T4  ak_to_nlm(ak(nlm))       vs  nlm (l<=k)                        roundtrip nlm -> a_k -> nlm
    T5  ak(ak_to_nlm(a_k))       vs  a_k                               roundtrip a_k -> nlm -> a_k
    T6  a_k:I = a_(k-2), tr(a2) = 1, for both caxes_to_ak and ak(nlm)  consistency between orders
    T7  invariance to weight scaling, c -> -c, and |c| != 1            caxes_to_ak and caxes_to_nlm

Errors are colored dark green if within double precision, dark orange if within single precision, and dark red if failed,
and each row ends with "passed (double)", "passed (single)", or "FAILED" according to its largest error. Untested orders show N/A.
"""

import sys
import numpy as np
from specfabpy import state, irrep, moments

L = 8
lm, nlm_len = state.get_lm(L)

KLIST     = (2,4,6,8)
KLIST_INV = (2,4,6) # orders with ak_to_nlm()
TOL_DOUBLE = 1e-12 # passed to double precision
TOL_SINGLE = 1e-6  # passed to single precision (e.g. closed-form routines with single-precision literals, accurate to ~1e-8); failed above this

caxes_to_ak = {2:moments.caxes_to_a2, 4:moments.caxes_to_a4, 6:moments.caxes_to_a6, 8:moments.caxes_to_a8}
nlm_to_ak   = {2:moments.a2,          4:moments.a4,          6:moments.a6,          8:moments.a8}
ak_to_nlm   = {2:state.a2_to_nlm,     4:state.a4_to_nlm,     6:state.a6_to_nlm}
nlmlen      = {k:(k+1)*(k+2)//2 for k in KLIST} # length of nlm truncated at l=k

rng = np.random.default_rng(1234)

#----------------------
# Ensembles
#----------------------

def unit(v): return v/np.linalg.norm(v, axis=-1)[...,None]

def singlemax(N, axis, spread): return unit(np.array(axis) + spread*rng.normal(size=(N,3)))

def girdle(N, normal, spread):
    n = unit(np.array(normal, dtype=float))
    v = rng.normal(size=(N,3)); v -= (v@n)[:,None]*n # in plane normal to n
    return unit(unit(v) + spread*rng.normal(size=(N,3)))

def isotropic(N): return unit(rng.normal(size=(N,3)))

ENSEMBLES = {
    'single max (tilted)' : singlemax(400, [1,1,2], 0.25),
    'girdle'              : girdle(400, [1,0,0], 0.1),
    'mixed'               : np.vstack([singlemax(150, [0,1,1], 0.15), girdle(150, [0,0,1], 0.2), isotropic(100)]),
}

#----------------------
# Helpers
#----------------------

GREEN, ORANGE, RED, RESET = '\033[38;5;28m', '\033[38;5;166m', '\033[38;5;124m', '\033[0m' # dark green, dark orange, dark red

def ak_ref(c, w, k):
    """
    Weighted outer products sum_n w_n c_n^k / sum_n w_n of unit c-axes
    """
    idx = 'abcdefgh'[:k]
    return np.einsum('n,' + ','.join('n'+i for i in idx) + '->' + idx, w/np.sum(w), *[c]*k)

def pad(nlm):
    out = np.zeros(nlm_len, dtype=complex); out[:len(nlm)] = nlm
    return out

def contract(a): return np.trace(a, axis1=-2, axis2=-1) # a_k:I

def maxerr(a, b): return np.amax(np.abs(np.asarray(a) - np.asarray(b)))

def color(e): return GREEN if e < TOL_DOUBLE else (ORANGE if e < TOL_SINGLE else RED)

def report(name, errs):
    """
    Print errors for each k in KLIST (N/A if not tested), each colored by precision, followed by the status of the largest error
    """
    emax = max(errs.values())
    status = 'passed (double)' if emax < TOL_DOUBLE else ('passed (single)' if emax < TOL_SINGLE else 'FAILED')
    vals = '   '.join(('%sk=%i: %.1e%s'%(color(errs[k]), k, errs[k], RESET)) if k in errs else ('k=%i: %7s'%(k, 'N/A')) for k in KLIST)
    print('  %-34s %s   %s%s%s'%(name, vals, color(emax), status, RESET))
    return emax < TOL_SINGLE

#----------------------
# Validation
#----------------------

allok = True

for name, c in ENSEMBLES.items():

    N = c.shape[0]
    w = rng.lognormal(mean=0, sigma=1, size=N)*37  # e.g. grain sizes, not normalized
    craw = c * rng.uniform(0.5, 2, size=N)[:,None] # not unit vectors
    craw *= rng.choice([-1,1], size=N)[:,None]     # random antipodal flips

    print('\n%s (N=%i, L=%i)'%(name, N, L))

    ### Representations under test
    nlm = state.caxes_to_nlm(craw, w, L)
    ak  = {k: caxes_to_ak[k](craw, w) for k in KLIST}
    akn = {k: nlm_to_ak[k](nlm) for k in KLIST} # a_k(nlm)

    ### T1: direct construction vs reference
    allok &= report('T1 caxes_to_ak vs outer products', {k: maxerr(ak[k], ak_ref(c, w, k)) for k in KLIST})

    ### T2-T3: across representations
    allok &= report('T2 ak(nlm) vs caxes_to_ak', {k: maxerr(akn[k], ak[k]) for k in KLIST})
    allok &= report('T3 ak_to_nlm(ak) vs caxes_to_nlm', {k: maxerr(ak_to_nlm[k](ak[k]), nlm[:nlmlen[k]]) for k in KLIST_INV})

    ### T4-T5: roundtrips
    allok &= report('T4 nlm -> ak -> nlm', {k: maxerr(ak_to_nlm[k](akn[k]), nlm[:nlmlen[k]]) for k in KLIST_INV})
    allok &= report('T5 ak -> nlm -> ak', {k: maxerr(nlm_to_ak[k](pad(ak_to_nlm[k](ak[k]))), ak[k]) for k in KLIST_INV})

    ### T6: consistency between orders
    for lbl, a in (('caxes_to_ak', ak), ('ak(nlm)', akn)):
        errs = {2: abs(np.trace(a[2]) - 1)}
        errs.update({k: maxerr(contract(a[k]), a[k-2]) for k in KLIST[1:]})
        allok &= report('T6 a_k:I = a_(k-2), %s'%(lbl), errs)

    ### T7: invariances
    w2, c2 = 5.3*w, -2.1*craw
    allok &= report('T7 invariance, caxes_to_ak', {k: maxerr(caxes_to_ak[k](c2, w2), ak[k]) for k in KLIST})
    nlm2 = state.caxes_to_nlm(c2, w2, L)
    allok &= report('T7 invariance, caxes_to_nlm', {k: maxerr(nlm2[:nlmlen[k]], nlm[:nlmlen[k]]) for k in KLIST}) # coefficients l<=k

print('\n%s%s%s (double precision < %.0e, single precision < %.0e)'%(GREEN if allok else RED, 'ALL TESTS PASSED' if allok else 'SOME TESTS FAILED', RESET, TOL_DOUBLE, TOL_SINGLE))
sys.exit(0 if allok else 1)
