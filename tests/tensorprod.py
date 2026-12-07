# N. M. Rathmann <rathmann@nbi.ku.dk>, 2026-

"""
Validation of the tensor products in tensorprod.f90 against numpy (mostly einsum).

Each routine is evaluated for a handful of random tensors/vectors. These are not symmetric, so errors in index order are caught.
Errors are colored dark green if within double precision, dark orange if within single precision, and dark red if failed,
and each row ends with "passed (double)", "passed (single)", or "FAILED" according to its largest error.
"""

import sys
import numpy as np
from specfabpy import tensorprod as tp

NSAMPLES = 5
TOL_DOUBLE = 1e-12 # passed to double precision
TOL_SINGLE = 1e-6  # passed to single precision; failed above this

rng = np.random.default_rng(1234)

#----------------------
# Helpers
#----------------------

GREEN, ORANGE, RED, RESET = '\033[38;5;28m', '\033[38;5;166m', '\033[38;5;124m', '\033[0m' # dark green, dark orange, dark red

def ein(sub): return lambda *X: np.einsum(sub, *X)

def maxerr(a, b): return np.amax(np.abs(np.asarray(a) - np.asarray(b)))

def color(e): return GREEN if e < TOL_DOUBLE else (ORANGE if e < TOL_SINGLE else RED)

def report(name, label, e):
    """
    Print the largest error, colored by precision, followed by its status
    """
    status = 'passed (double)' if e < TOL_DOUBLE else ('passed (single)' if e < TOL_SINGLE else 'FAILED')
    print('  %-16s %-22s %s%.1e   %s%s'%(name, label, color(e), e, status, RESET))
    return e < TOL_SINGLE

#----------------------
# Tests
#----------------------

R2, R4, R6, R8 = (3,)*2, (3,)*4, (3,)*6, (3,)*8 # shapes of rank-2,4,6,8 tensors

TESTS = [ # (name, routine, numpy reference as einsum subscripts or (label, function), shapes of random arguments)
    ('anticommutator', tp.anticommutator, ('A.B + B.A', lambda A,B: A@B + B@A), [R2, R2]),
    ('diag',           tp.diag,           ('np.diag(v)', np.diag),               [(5,)]),
    ('outer 3x3',      tp.outer,          'i,j->ij',                             [(3,), (3,)]),
    ('outer 6x6',      tp.outer,          'i,j->ij',                             [(6,), (6,)]),
    ('outer 9x9',      tp.outer,          'i,j->ij',                             [(9,), (9,)]),
    ('outer 6x3',      tp.outer,          'i,j->ij',                             [(6,), (3,)]),
    ('outer4',         tp.outer4,         'i,j,k,l->ijkl',                       [(3,)]*4),
    ('outer6',         tp.outer6,         'i,j,k,l,m,n->ijklmn',                 [(3,)]*6),
    ('outermat',       tp.outermat,       'ij,kl->ijkl',                         [R2, R2]),
    ('sinn13 (n=3)',   tp.sinn13,         'i,ijk->jk',                           [(3,), (3,3,3)]),
    ('sinn13 (n=6)',   tp.sinn13,         'i,ijk->jk',                           [(6,), (6,3,3)]),
    ('dinn',           tp.dinn,           'ij,ji',                               [R2, R2]),
    ('dinn42',         tp.dinn42,         'lkij,ji->lk',                         [R4, R2]),
    ('dinn42_fl',      tp.dinn42_fl,      'lkij,jl->ki',                         [R4, R2]),
    ('dinn44',         tp.dinn44,         'lkij,jikl',                           [R4, R4]),
    ('dinn62',         tp.dinn62,         'nmlkij,ji->nmlk',                     [R6, R2]),
    ('dinn82',         tp.dinn82,         'ponmlkij,ji->ponmlk',                 [R8, R2]),
    ('dinn84',         tp.dinn84,         'ponmlkij,jikl->ponm',                 [R8, R4]),
]

print('\ntensorprod vs numpy (%i random samples each)'%(NSAMPLES))
allok = True

for name, f, ref, shapes in TESTS:
    label, fref = (ref, ein(ref)) if isinstance(ref, str) else ref
    err = 0.0
    for _ in range(NSAMPLES):
        X = [rng.normal(size=s) for s in shapes]
        err = max(err, maxerr(f(*X), fref(*X)))
    allok &= report(name, label, err)

print('\n%s%s%s (double precision < %.0e, single precision < %.0e)'%(GREEN if allok else RED, 'ALL TESTS PASSED' if allok else 'SOME TESTS FAILED', RESET, TOL_DOUBLE, TOL_SINGLE))
sys.exit(0 if allok else 1)
