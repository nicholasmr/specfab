# N. M. Rathmann <rathmann@nbi.ku.dk>, 2026-

"""
Validation of the homogenizations and enhancement factors in viscoplastic.f90:

    T1  single grain       A delta-function fabric (or one discrete grain) reproduces the grain rheology for any stress tau:
                             fwdrheo_tiso_Sachs(tau, delta(c), gEi,gn)  = fwdrheo_tiso(tau, 1,gn, c, gEi)
                             fwdrheo_tiso_Taylor(tau, delta(c), gEi,1)  = fwdrheo_tiso(tau, 1,1, c, gEi)
                             fwdrheo_tSchmid_Sachs(tau, delta(c), 1)    = fwdrheo_Schmid(tau, 1,1, c)
                             fwdrheo_ortho_Sachs(tau, ai(grain), gEi,1) = fwdrheo_ortho(tau, 1,1, b,n,v, gEi), where ai = single-grain moments of the slip-system axes
    T2  isotropic fabric   E = 1 in all six directions of a random frame, for the tiso, Schmid, DECAF, and ortho (continuous and discrete) enhancement factors

T1 reports the largest relative error, and T2 the largest |E-1|, over NSAMPLES random grains, grain parameters, stresses, and frames.
In T2 the tiso, Schmid, and continuous ortho rows are 1 by construction (numerator and denominator are the same calculation),
whereas the DECAF (<D> = 1) and discrete ortho rows are not. The discrete isotropic ensemble is the 60 rotations of the icosahedral group
applied to a random frame, which reproduces the isotropic moments <q^2>, <q^4>, and <q_j^2 q_k^2> exactly.

Errors are colored dark green if within double precision, dark orange if within single precision, and dark red if failed,
and each row ends with "passed (double)", "passed (single)", or "FAILED" according to its largest error.
"""

import sys
import numpy as np
from scipy.spatial.transform import Rotation
from specfabpy import viscoplastic as vp, state, moments

L        = 8 # truncation of delta and isotropic states (gn=3 Sachs requires L >= 8)
NSAMPLES = 50 # random samples per test

TOL_DOUBLE = 1e-12 # passed to double precision
TOL_SINGLE = 1e-6 # passed to single precision; failed above this

rng = np.random.default_rng(1234)

#----------------------
# Random samples
#----------------------

def logu(lo, hi, size=None): return 10**rng.uniform(np.log10(lo), np.log10(hi), size) # log-uniform on [lo,hi]

def dev():
    """
    Random deviatoric (symmetric traceless) 3x3 matrix
    """
    X = rng.normal(size=(3,3))
    X = (X + X.T)/2
    return X - np.trace(X)/3*np.eye(3)

def frame():
    """
    Random orthonormal frame, rows are (e1,e2,e3)
    """
    return np.linalg.qr(rng.normal(size=(3,3)))[0].T

def gEi_ortho():
    """
    Random orthotropic grain enhancement factors (Ebb,Enn,Evv,Env,Ebv,Enb), whose longitudinal part must fulfill the triangle inequality (n=1)
    """
    while True:
        gEi = np.concatenate((logu(0.5,2, 3), logu(0.1,10, 3)))
        if np.all(2*gEi[:3] < np.sum(gEi[:3])): return gEi

def delta(c): return state.caxes_to_nlm(np.array([c]), [1.0], L) # delta-function fabric along c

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
    print('  %-24s %s   %s%s%s'%(name, vals, color(emax), status, RESET))
    return emax < TOL_SINGLE

allok = True
print('\nHomogenization and enhancement-factor validation (%i random samples per test)'%(NSAMPLES))

#----------------------
# T1: single grain reproduces the grain rheology
#----------------------

e = {k: 0.0 for k in ('tiso Sachs gn=1', 'gn=3', 'Taylor', 'Schmid', 'ortho')}
for _ in range(NSAMPLES):
    tau    = dev() # random stress
    c      = frame()[0] # random grain c-axis
    b,n,v  = frame() # random grain slip-system axes (ortho)
    gEi    = logu(0.1,10, 2) # random tiso grain parameters (Emm,Emt)
    gEio   = gEi_ortho() # random ortho grain parameters
    nlm    = delta(c) # delta-function fabric along c
    ai     = moments.ai_ortho_discrete(np.array([b,n,v])[:,:,None]) # (a2_i, a4_ii, a4_jk) of the single ortho grain
    for gn in (1, 3):
        e['tiso Sachs gn=1' if gn == 1 else 'gn=3'] = max(e['tiso Sachs gn=1' if gn == 1 else 'gn=3'], relerr(vp.fwdrheo_tiso_Sachs(tau, nlm, gEi,gn), vp.fwdrheo_tiso(tau, 1,gn, c, gEi)))
    e['Taylor'] = max(e['Taylor'], relerr(vp.fwdrheo_tiso_Taylor(tau, nlm, gEi,1),  vp.fwdrheo_tiso(tau, 1,1, c, gEi)))
    e['Schmid'] = max(e['Schmid'], relerr(vp.fwdrheo_tSchmid_Sachs(tau, nlm, 1),    vp.fwdrheo_Schmid(tau, 1,1, c)))
    e['ortho']  = max(e['ortho'],  relerr(vp.fwdrheo_ortho_Sachs(tau, *ai, gEio,1), vp.fwdrheo_ortho(tau, 1,1, b,n,v, gEio)))
allok &= report('T1 single grain', e)

#----------------------
# T2: isotropic fabric gives E = 1
#----------------------

nlm_iso = state.nlm_iso(L)
ico = Rotation.create_group('I').as_matrix() # 60 rotations of the icosahedral group

e = {k: 0.0 for k in ('tiso a=0 gn=1', 'a=0 gn=3', 'a=0.5', 'a=1', 'Schmid', 'DECAF', 'ortho', 'ortho discrete')}
for _ in range(NSAMPLES):
    e1,e2,e3 = frame() # random frame for the enhancement factors
    gEi      = logu(0.1,10, 2) # random tiso grain parameters
    gEio     = gEi_ortho() # random ortho grain parameters
    Emin     = logu(0.01,1) # random CAFFE parameters
    Emax     = logu(1,100)
    q        = np.einsum('gij,kj->kgi', ico, frame()) # isotropic ensemble of slip-system axes, q[axis, grain, xyz]
    for k, alpha, gn in (('tiso a=0 gn=1',0,1), ('a=0 gn=3',0,3), ('a=0.5',0.5,1), ('a=1',1,1)):
        e[k] = max(e[k], np.amax(np.abs(vp.Ei_tiso(nlm_iso, e1,e2,e3, gEi,alpha,gn) - 1)))
    e['Schmid']  = max(e['Schmid'],  np.amax(np.abs(vp.Ei_tSchmid(nlm_iso, e1,e2,e3, 1) - 1)))
    e['DECAF']   = max(e['DECAF'],   np.amax(np.abs(vp.Ei_DECAF(nlm_iso, e1,e2,e3, Emin,Emax, 1) - 1)))
    e['ortho']   = max(e['ortho'],   np.amax(np.abs(vp.Ei_ortho(nlm_iso,nlm_iso,nlm_iso, e1,e2,e3, gEio,0,1) - 1)))
    e['ortho discrete'] = max(e['ortho discrete'], np.amax(np.abs(vp.Ei_ortho_discrete(q[0],q[1],q[2], e1,e2,e3, gEio,0,1) - 1)))
allok &= report('T2 isotropic fabric', e)

print('\n%s%s%s (double precision < %.0e, single precision < %.0e)'%(GREEN if allok else RED, 'ALL TESTS PASSED' if allok else 'SOME TESTS FAILED', RESET, TOL_DOUBLE, TOL_SINGLE))
sys.exit(0 if allok else 1)
