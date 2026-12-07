# N. M. Rathmann <rathmann@nbi.ku.dk>, 2026-

"""
Validation of the rotation routines rotate_vector() and rotate_nlm():

    T1  rotate_vector           rotate_vector(v, theta,phi) = R.v, where scipy gives R = Ry(theta).Rz(phi) (rotation by phi about z, then by theta about y)
    T2  rotate_nlm roundtrip    rotating nlm by (theta,phi), and back by (-theta,0) and then (0,-phi), returns nlm
    T3  rotate_nlm vs c-axes    rotate_nlm(caxes_to_nlm(c), theta,phi) = caxes_to_nlm(rotate_vector(c, theta,phi)) for random c-axis ensembles c

Each test reports the largest error over a few special and NSAMPLES random rotations, and T2-T3 do so for each truncation L.
"""

import sys
import numpy as np
from scipy.spatial.transform import Rotation
from specfabpy import state

LLIST    = (2, 4, 8, 12, 20) # T2-T3 truncations
NSAMPLES = 20                # random rotations per test and L
NGRAINS  = 50                # c-axes per random ensemble

TOL_DOUBLE = 1e-12 # passed to double precision
TOL_SINGLE = 1e-6  # passed to single precision; failed above this

rng = np.random.default_rng(1234)

#----------------------
# Random samples
#----------------------

def angles():
    """
    Rotation angles (theta,phi): a few special cases followed by NSAMPLES random ones
    """
    special = [(0,0), (np.pi/2,0), (0,np.pi/2), (np.pi,np.pi/3)]
    return special + [(rng.uniform(0,np.pi), rng.uniform(-np.pi,np.pi)) for _ in range(NSAMPLES)]

def caxes_rand():
    """
    Random ensemble of c-axes (grain no, xyz) and weights (caxes_to_nlm() normalizes both)
    """
    return rng.normal(size=(NGRAINS,3)), rng.uniform(0.5,2, NGRAINS)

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
    vals = '   '.join('%s%s: %.1e%s'%(color(e), lbl, e, RESET) for lbl,e in errs.items())
    print('  %-26s %s   %s%s%s'%(name, vals, color(emax), status, RESET))
    return emax < TOL_SINGLE

allok = True
print('\nRotation validation')

#----------------------
# T1: rotate_vector
#----------------------

e = {'R.v': 0.0}
for theta, phi in angles():
    R = Rotation.from_euler('zy', [phi, theta]) # by phi about z, then by theta about y (fixed axes)
    for v in rng.normal(size=(5,3)):
        w = state.rotate_vector(v, theta,phi) # rotated vector
        e['R.v'] = max(e['R.v'], maxerr(w, R.apply(v)))
allok &= report('T1 rotate_vector', e)

#----------------------
# T2: rotate_nlm roundtrip
#----------------------

e = {}
for L in LLIST:
    e['L=%i'%(L)] = 0.0
    for theta, phi in angles():
        nlm      = state.caxes_to_nlm(*caxes_rand(), L)                          # random state
        nlm_rot  = state.rotate_nlm(nlm, theta,phi)                              # rotated by (theta,phi)
        nlm_back = state.rotate_nlm(state.rotate_nlm(nlm_rot, -theta,0), 0,-phi) # rotated back: by -theta about y, then by -phi about z
        e['L=%i'%(L)] = max(e['L=%i'%(L)], maxerr(nlm_back, nlm))
allok &= report('T2 rotate_nlm roundtrip', e)

#----------------------
# T3: rotate_nlm vs rotated c-axes
#----------------------

e = {}
for L in LLIST:
    e['L=%i'%(L)] = 0.0
    for theta, phi in angles():
        c, w    = caxes_rand()                                              # random c-axes and weights
        c_rot   = np.array([state.rotate_vector(ci, theta,phi) for ci in c]) # rotated c-axes
        nlm_rot = state.rotate_nlm(state.caxes_to_nlm(c, w, L), theta,phi)   # rotated state
        nlm_ref = state.caxes_to_nlm(c_rot, w, L)                            # state of rotated c-axes
        e['L=%i'%(L)] = max(e['L=%i'%(L)], maxerr(nlm_rot, nlm_ref))
allok &= report('T3 rotate_nlm vs c-axes', e)

print('\n%s%s%s (double precision < %.0e, single precision < %.0e)'%(GREEN if allok else RED, 'ALL TESTS PASSED' if allok else 'SOME TESTS FAILED', RESET, TOL_DOUBLE, TOL_SINGLE))
sys.exit(0 if allok else 1)
