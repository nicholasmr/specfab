# N. M. Rathmann <rathmann@nbi.ku.dk>, 2026-

"""
Roundtrip validation of the Mandel and Voigt representations of symmetric tensors:

    T1  Mandel  3x3 <-> 6x1       mvec_to_mat(mat_to_mvec(S)) = S,   mat_to_mvec(mvec_to_mat(v)) = v
    T2  Mandel  3x3x3x3 <-> 6x6   mmat_to_a4(a4_to_mmat(A)) = A,     a4_to_mmat(mmat_to_a4(M)) = M
    T3  Voigt   3x3 <-> 6x1       vvec_to_mat(mat_to_vvec(S)) = S,   mat_to_vvec(vvec_to_mat(v)) = v
    T4  Mandel  a4 <-> 6x6 via nlm   mmat_to_a4(a4_Mandel(nlm)) = a4,   a4_to_mmat(a4) = a4_Mandel(nlm), where nlm = a4_to_nlm(a4)

S are random symmetric matrices, A are random rank-4 tensors with minor symmetries (A_ijkl = A_jikl = A_ijlk) and fully symmetric ones,
and v, M are arbitrary 6x1 vectors and 6x6 matrices. In T4, a4 is a valid structure tensor (fully symmetric with unit double trace),
so that a4_to_nlm() is exact. Each test reports the largest error over all samples in both directions.

Errors are colored dark green if within double precision, dark orange if within single precision, and dark red if failed,
and each row ends with "passed (double)", "passed (single)", or "FAILED" according to its largest error.
"""

import sys
import itertools
import numpy as np
from specfabpy import state, irrep, moments

NSAMPLES = 1000
TOL_DOUBLE = 1e-12 # passed to double precision
TOL_SINGLE = 1e-6  # passed to single precision; failed above this

rng = np.random.default_rng(1234)

#----------------------
# Random samples
#----------------------

def sym2():
    S = rng.normal(size=(3,3))
    return (S + S.T)/2

def minorsym4():
    """
    Rank-4 tensor with minor symmetries A_ijkl = A_jikl = A_ijlk
    """
    Q = rng.normal(size=(3,3,3,3))
    return (Q + Q.transpose(1,0,2,3) + Q.transpose(0,1,3,2) + Q.transpose(1,0,3,2))/4

def fullsym4():
    """
    Fully symmetric rank-4 tensor (invariant to all index permutations), like a4
    """
    Q = rng.normal(size=(3,3,3,3))
    return sum(Q.transpose(p) for p in itertools.permutations(range(4)))/24

def a4like():
    """
    Valid structure tensor a4 = <c^4> (fully symmetric with unit double trace): isotropic a4 plus a random fully symmetric perturbation
    """
    I = np.eye(3)
    A = moments.a4_iso + 0.1*fullsym4()
    return A/np.einsum('iijj->', A)

#----------------------
# Helpers
#----------------------

GREEN, ORANGE, RED, RESET = '\033[38;5;28m', '\033[38;5;166m', '\033[38;5;124m', '\033[0m' # dark green, dark orange, dark red

def maxerr(a, b): return np.amax(np.abs(np.asarray(a) - np.asarray(b)))

def color(e): return GREEN if e < TOL_DOUBLE else (ORANGE if e < TOL_SINGLE else RED)

def report(name, errs):
    """
    Print errors for each roundtrip direction, each colored by precision, followed by the status of the largest error
    """
    emax = max(errs.values())
    status = 'passed (double)' if emax < TOL_DOUBLE else ('passed (single)' if emax < TOL_SINGLE else 'FAILED')
    vals = '   '.join('%s%s: %.1e%s'%(color(e), lbl, e, RESET) for lbl,e in errs.items())
    print('  %-30s %s   %s%s%s'%(name, vals, color(emax), status, RESET))
    return emax < TOL_SINGLE

#----------------------
# Validation
#----------------------

err = {key: 0.0 for key in ('T1 S', 'T1 v', 'T2 A', 'T2 M', 'T3 S', 'T3 v', 'T4 A', 'T4 M')}

for _ in range(NSAMPLES):

    S, v, M = sym2(), rng.normal(size=6), rng.normal(size=(6,6))

    ### T1: Mandel 3x3 <-> 6x1
    err['T1 S'] = max(err['T1 S'], maxerr(irrep.mvec_to_mat(irrep.mat_to_mvec(S)), S))
    err['T1 v'] = max(err['T1 v'], maxerr(irrep.mat_to_mvec(irrep.mvec_to_mat(v)), v))

    ### T2: Mandel 3x3x3x3 <-> 6x6
    for A in (minorsym4(), fullsym4()):
        err['T2 A'] = max(err['T2 A'], maxerr(irrep.mmat_to_a4(irrep.a4_to_mmat(A)), A))
    err['T2 M'] = max(err['T2 M'], maxerr(irrep.a4_to_mmat(irrep.mmat_to_a4(M)), M))

    ### T3: Voigt 3x3 <-> 6x1
    err['T3 S'] = max(err['T3 S'], maxerr(irrep.vvec_to_mat(irrep.mat_to_vvec(S)), S))
    err['T3 v'] = max(err['T3 v'], maxerr(irrep.mat_to_vvec(irrep.vvec_to_mat(v)), v))

    ### T4: Mandel matrix of a4 via the spectral representation
    a4   = a4like()
    mmat = moments.a4_Mandel(state.a4_to_nlm(a4))
    err['T4 A'] = max(err['T4 A'], maxerr(irrep.mmat_to_a4(mmat), a4))
    err['T4 M'] = max(err['T4 M'], maxerr(irrep.a4_to_mmat(a4), mmat))

print('\nMandel and Voigt roundtrips (%i random samples each)'%(NSAMPLES))
allok = True
allok &= report('T1 Mandel 3x3 <-> 6x1',     {'S->v->S': err['T1 S'], 'v->S->v': err['T1 v']})
allok &= report('T2 Mandel 3x3x3x3 <-> 6x6', {'A->M->A': err['T2 A'], 'M->A->M': err['T2 M']})
allok &= report('T3 Voigt 3x3 <-> 6x1',      {'S->v->S': err['T3 S'], 'v->S->v': err['T3 v']})
allok &= report('T4 Mandel a4 <-> 6x6 via nlm', {'a4->nlm->M->a4': err['T4 A'], 'M(a4) vs M(nlm)': err['T4 M']})

print('\n%s%s%s (double precision < %.0e, single precision < %.0e)'%(GREEN if allok else RED, 'ALL TESTS PASSED' if allok else 'SOME TESTS FAILED', RESET, TOL_DOUBLE, TOL_SINGLE))
sys.exit(0 if allok else 1)
