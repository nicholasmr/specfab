# N. M. Rathmann <rathmann@nbi.ku.dk>, 2022-

"""
Firedrake port of the FEniCS CPO class (../fenics/CPO.py)

DEFINITIONS

s               : fabric state vector [n_0^0, n_2^0, n_2^1, n_2^2, ...], where n_l^m (nlm in code) are the harmonic expansion coefficients
a2              : 2nd order orientation (structure) tensor
lami            : eigenvalues of a2
mi              : fabric principal directions {m1,m2,m3} (eigenvectors of a2)
Ei              : directional enhancement factors w.r.t. some frame {e1,e2,e3}, e.g. {m1,m2,m3}
realreg_nu      : real-space stabilization (multiplicative constant of real-space Laplacian)
theta           : time weighting of advection in transient problems, theta=1 => backward Euler (smears fabric fronts), theta=0.5 => Crank-Nicolson
orireg_nu_mul   : multiplier of orientation-space regularization magnitude
iota            : plastic spin free parameter, iota=1 => deck-of-cards behavior
Gamma0          : DDRX rate factor so that Gamma=Gamma0*(D-<D>), where D is the deformability
Lambda0         : CDRX rate factor

DIFFERENCES TO FENICS VERSION

boundaries      : tuple of mesh boundary ids (subdomain ids are intrinsic to firedrake meshes, so no MeshFunction is needed)
kw_project      : passed to firedrake's project(), e.g. dict(solver_parameters={'ksp_type':'cg', 'pc_type':'hypre'})
lin_sp, nlin_sp : PETSc solver parameters for the linear (transient/steady LROT) and nonlinear (steady DDRX) problems
Mk_*            : dynamical matrices are stored as one tensor-valued function per k (rr, ri, ir, ii) rather than as a list of matrix rows
get_s_comp(V)   : returns (sr, si) as numpy arrays [node,coef] on V (self.V or self.V0) rather than lists of scalar functions
"""

#import code # code.interact(local=locals())
import copy
import numpy as np
from firedrake import *
from firedrake.exceptions import ConvergenceError
import matplotlib.tri as tri
from .. import constants, state, utils, reducedrep

class CPO():

    """
    Class representing the marginal distribution of a single crystallographic axis
    """

    def __init__(self, mesh, boundaries, L=8, modelplane='xz', ds=None, nvec=None,
            realreg_nu=1e-3, realreg_type='uniform', realreg_nu_min=0,
            orireg_nu_mul=1, orireg_alt=None, theta=0.5,
            kw_project=dict(), **kwargs
        ):

        if modelplane not in ['xz', 'xy', 'yz']: raise ValueError('modelplane "%s" not supported'%(modelplane))

        ### Setup

        self.mesh, self.boundaries = mesh, boundaries
        self.modelplane = modelplane
        self.ISREAL = (self.modelplane=='xz')

        self.ds = ds   if ds   is not None else Measure('ds', domain=self.mesh)
        self.n  = nvec if nvec is not None else FacetNormal(self.mesh)

        self.L = int(L) # spectral truncation
        self.lm, self.nlm_len = state.get_lm(self.L)
        self.rnlm_len = int(reducedrep.rnlm_lenvec[self.L]) # python int (numpy ints in UFL shapes break UFL)

        self.rnlm_iso  = [constants.snorm] + [0]*(self.rnlm_len-1) # normalized isotropic state
        self.rnlm_zero = [0]*(self.rnlm_len)

        self.update_aux_elebased = True

        ### Regularization: real space (R^3)
        # specfab does not use any sophisticated stabilization at this point, but relies a poor-man's (isotropic) laplacian term that simply spatially smooths the solution

        self.realreg_type   = realreg_type   # "uniform" (constant laplacian prefactor) or "local" (spatially-varying laplacian prefactor depending on cell size and velocity magnitude)
        self.realreg_nu     = realreg_nu     # magnitude of laplacian prefactor (strength of R^3 regularization)
        self.realreg_nu_min = realreg_nu_min # small floor used only for the "local" regularization type; this is the value when velocities are zero

        ### Time stepping
        # only advection is theta-weighted; backward Euler (theta=1) acts as a real-space diffusion of magnitude |u|^2*dt/2

        self.theta = theta # keep |u|*dt below the element size if theta=0.5

        ### Regularization: orientation space (S^2)
        # specfab provides a recommended regularization operator (M_REG), which is a optimized hyper-laplacian diffusion for a given truncation L

        self.orireg_nu_mul = orireg_nu_mul # Multiply the default magnitude of orientation-space regularization by this factor
        self.orireg_alt    = orireg_alt    # If != (None,None) then use this alternative (prefactor, exponent)-pair for hyper-laplacian regularization (overrides the default, optimized pair)

        ### Function spaces: CPO dynamics

        ele = ('CG',1) # ordinary linear elements

        # state space
        self.R = FunctionSpace(self.mesh, *ele)
        self.V = VectorFunctionSpace(self.mesh, *ele, dim=self.rnlm_len) # rnlm_len copies of R
        self.numdofs = self.R.dof_dset.size # number of nodes owned by this process (MPI)
        self.dofs = range(self.numdofs)
        self.srng = range(self.rnlm_len)
        self.krng = range(1) if self.ISREAL else range(4) # real-value-decomposed operator parts needed, ordering: rr, ri, ir, ii

        # vectors and tensors
        self.U = VectorFunctionSpace(self.mesh, *ele, dim=3) # for vectors
        self.G = TensorFunctionSpace(self.mesh, *ele, shape=(2,2)) # strain-rate and spin function space
        self.T = TensorFunctionSpace(self.mesh, *ele, shape=(3,3))
        self.M = TensorFunctionSpace(self.mesh, *ele, shape=(self.rnlm_len,self.rnlm_len)) # dynamical matrices

        # nodal coordinates and triangulation for plotting (CG1 node ordering)
        self.coords = np.array(Function(VectorFunctionSpace(self.mesh, *ele)).interpolate(SpatialCoordinate(self.mesh)).dat.data_ro_with_halos.T) # [xy,node]
        self.triang = tri.Triangulation(*self.coords, triangles=self.R.cell_node_list)

        if self.ISREAL: # xz model plane
            self.S = self.V
            # Test and trial functions
            self.sr = TrialFunction(self.S) # unknowns (real part of nlm coefs)
            self.wr = TestFunction(self.S)  # weight functions (real part of nlm coefs)
        else:
            self.S = self.V * self.V # real, imag components
            # Test and trial functions
            self.sr, self.si = TrialFunctions(self.S) # unknowns (real, imag part of nlm coefs)
            self.wr, self.wi = TestFunctions(self.S)  # weight functions (real, imag part of nlm coefs)

        # Solution containers
        self.s  = Function(self.S) # current solution
        self.s0 = Function(self.S) # previous solution

        # Dynamical matrices M_ij at each node; index order: Mk_*[k][i,j] where k = rr, ri, ir, ii
        self.Mk_LROT     = [Function(self.M) for kk in self.krng]
        self.Mk_DDRX_src = [Function(self.M) for kk in self.krng]
        self.Mk_CDRX     = [Function(self.M) for kk in self.krng]
        self.Mk_REG      = [Function(self.M) for kk in self.krng]

        ### Function spaces: derived material quantities (*0)

        ele0 = ('DG',0) # DG0 is a tested safe element type for prescribing material properties in transient problems

        # state space
        self.R0 = FunctionSpace(self.mesh, *ele0)
        self.V0 = VectorFunctionSpace(self.mesh, *ele0, dim=self.rnlm_len)
        self.numdofs0 = self.R0.dof_dset.size
        self.dofs0 = np.arange(self.numdofs0)

        # vectors and tensors
        self.U0 = VectorFunctionSpace(self.mesh, *ele0, dim=3) # for vectors
        self.G0 = TensorFunctionSpace(self.mesh, *ele0, shape=(2,2))
        self.T0 = TensorFunctionSpace(self.mesh, *ele0, shape=(3,3))

        ### Solver config

        self.kw_project = kw_project
        self.qdeg = 4 # None = use default
        self.rtolint = 1e-4
        self.lin_sp = {'ksp_type': 'gmres', 'pc_type': 'bjacobi', 'sub_pc_type': 'ilu'} # fastest tested are: gmres, bicgstab, tfqmr (note this is a non-symmetric system); bjacobi+ilu equals ilu in serial
        self.nlin_sp = {'snes_type': 'newtonls',
                        'snes_linesearch_type': 'bt', # or 'l2', 'nleqerr'
                        'snes_max_it': 30,
                        'snes_rtol': self.rtolint, # is varied in nonlinear solver below
                        'snes_atol': 1e-10,
                        'snes_monitor': None,
                        'ksp_type': 'preonly',
                        'pc_type': 'lu',
                        'pc_factor_mat_solver_type': 'mumps'}

    """
    CPO DYNAMICS
    """

    def initialize(self, sr=None, si=None):

        ### Initialize uniform CPO field

        if sr is None: sr, si = self.rnlm_iso, self.rnlm_zero
        s = Function(self.S)
        if self.ISREAL:
            s.interpolate(Constant(sr)) # real part
        else:
            s.subfunctions[0].interpolate(Constant(sr)) # real part
            s.subfunctions[1].interpolate(Constant(si)) # imag part
        self.set_state(s)


    def set_state(self, s, interp=False):

        if interp:
            raise ValueError('CPO.set_state() supports only setting function space vars, not interpolating expressions or constants.')
        else:
            self.s.assign(s)
            self.s0.assign(s)
            self.update_aux()


    def set_BCs(self, sr, si, domids):

        self.bcs = []
        for ii, did in enumerate(domids):
            if self.ISREAL:
                self.bcs += [DirichletBC(self.S, sr[ii], did)] # real part
            else:
                self.bcs += [DirichletBC(self.S.sub(0), sr[ii], did)] # real part
                self.bcs += [DirichletBC(self.S.sub(1), si[ii], did)] # imag part


    def set_isotropic_BCs(self, domids):

        ### Easy setting of isotropic boundary conditions

        sr = [Constant(self.rnlm_iso)]  * len(domids)
        si = [Constant(self.rnlm_zero)] * len(domids)
        self.set_BCs(sr, si, domids)


    def evolve(self, u, S, dt, iota=+1, Gamma0=None, Lambda0=None, **kwargs):

        ### CPO solver, called to step CPO field forward in time by amount dt

        self.s0.assign(self.s) # current state must be set
        s = (self.sr,None) if self.ISREAL else (self.sr,self.si) # (sr, si)
        F = self.weakform(*s, u,S, dt, iota,Gamma0,Lambda0, **kwargs)
        solve(lhs(F)==rhs(F), self.s, bcs=self.bcs, solver_parameters=self.lin_sp)
        if dt is not None: self.update_aux() # if dt==None evolve() was called by solvesteady() and we let it update the numpy nodal states instead


    def solvesteady(self, u, S, iota=+1, Gamma0=None, Lambda0=None, LROT_guess=False, pcont=3, realreg_nu_mul=1, **kwargs):

        ### Staedy state CPO solver (d/dt = 0)

        isLIN = Gamma0 is None
        dt = None # select steady problem

        if isLIN or LROT_guess:

            print('*** Solving linear problem %s'%('(for initial guess)' if (LROT_guess and (Gamma0 is not None)) else ''))
            self.evolve(u,S, dt, iota=iota, Gamma0=None, Lambda0=Lambda0, **kwargs) # solution stored in self.s

        if not isLIN:

            print('*** Solving nonlinear problem (successively scaling the DDRX rate by pcont)')

            ### Continuation steps (pcont=0 already solved before entering here: self.s is the linear solution)

            psteps = np.linspace(0,1,int(pcont)+1)[1:] if np.isscalar(pcont) else np.array(pcont, dtype=float) # scalar: number of steps; list/array: explicit steps
            pk = Constant(psteps[0]) # continuation parameter scaling the DDRX rate (0 = no DDRX, 1 = full DDRX)

            ### Step through pcont; a failed step is retried from the midpoint between the last converged value and that step

            self.realreg_nu0 = copy.copy(self.realreg_nu)
            self.realreg_nu *= realreg_nu_mul # deprecated, just set self.realreg_nu to the desired value

            s_prev = self.s.copy(deepcopy=True)
            p_prev = 0.0
            todo   = list(psteps) # remaining pk values to solve for
            while todo:
                p = todo[0]
                pk.assign(p)
                rtol = 1e-10 if len(todo)==1 else self.rtolint # tight only at the final step
                self.nlin_sp['snes_rtol'] = rtol
                print('::: cont. param. = %i%% w/ tol = %.1e'%(p*100,rtol))
                s = (self.s, None) if self.ISREAL else split(self.s) # real and imag parts of "s" (sr, si)
                F = self.weakform(*s, u,S, dt, iota, pk*Gamma0, Lambda0, **kwargs)
                problem = NonlinearVariationalProblem(F, self.s, bcs=self.bcs, J=derivative(F, self.s))
                solver  = NonlinearVariationalSolver(problem, solver_parameters=self.nlin_sp)
                try:    solver.solve(); conv = True
                except ConvergenceError: conv = False
                if conv:
                    todo.pop(0)
                    p_prev = p
                    s_prev.assign(self.s)
                else:
                    self.s.assign(s_prev) # discard failed (possibly NaN) iterate
                    if p-p_prev < 1e-4: raise RuntimeError('!!! continuation stalled at pk=%.3e'%(p_prev))
                    todo.insert(0, 0.5*(p_prev+p)) # retry with half step

            self.realreg_nu = self.realreg_nu0 # revert adjustment

        self.update_aux()


    def weakform(self, sr,si, u,S, dt, iota,Gamma0,Lambda0, ADVEC=True, D=None,W=None):

        ### Get UFL weak form

        ENABLE_LROT = iota is not None
        ENABLE_DDRX = (Gamma0 is not None) and (S is not None)
        ENABLE_CDRX = Lambda0 is not None
        ENABLE_REG  = True
        STEADY      = (dt is None)

        ### Determine nodal strain-rate, spin and stress tensors

        if D is not None:
            # Nodal values are directly passed (3x3 tensors on CG1)
            D3 = D.dat.data_ro.reshape((-1, 3, 3))
            W3 = W.dat.data_ro.reshape((-1, 3, 3))
            if ENABLE_DDRX: S3 = S.dat.data_ro.reshape((-1, 3, 3))
        else:
            # 2x2 nodal tensors -> 3x3 for CPO problem (order [node,3,3])
            D3 = self.mat3d(project( sym(grad(u)), self.G, **self.kw_project).dat.data_ro) # strain rate
            W3 = self.mat3d(project(skew(grad(u)), self.G, **self.kw_project).dat.data_ro) # spin
            if ENABLE_DDRX: S3 = self.mat3d(project(S, self.G, **self.kw_project).dat.data_ro) # stress

        ### Construct dynamical operators (matrices) for each CPO process

        # Get the four (kk=1,2,3,4) real-value-decomposed, reduced-form CPO operators (M) at each node (index nn) as np arrays
        # Index order: Mk_*[kk,nn,i,j], where i,j dimensions are rnlm_len long
        lens = (self.nlm_len, self.rnlm_len)
        if ENABLE_LROT: Mk_LROT     = reducedrep.Mk_LROT_arr(D3,W3,iota, *lens)
        if ENABLE_DDRX: Mk_DDRX_src = reducedrep.Mk_DDRX_src_arr(S3, *lens)
        if ENABLE_CDRX: Mk_CDRX     = reducedrep.Mk_CDRX_arr(self.numdofs, *lens)
        if ENABLE_REG:  Mk_REG      = self.orireg_nu_mul*reducedrep.Mk_REG_arr(D3, *lens) if self.orireg_alt is None else reducedrep.Mk_REG0_arr(D3, *self.orireg_alt, *lens)

        # Populate entries of UFL matrices
        for kk in self.krng:
            if ENABLE_LROT: self.Mk_LROT[kk].dat.data[:]     = Mk_LROT[kk]
            if ENABLE_DDRX: self.Mk_DDRX_src[kk].dat.data[:] = Mk_DDRX_src[kk]
            if ENABLE_CDRX: self.Mk_CDRX[kk].dat.data[:]     = Mk_CDRX[kk]
            if ENABLE_REG:  self.Mk_REG[kk].dat.data[:]      = Mk_REG[kk]

        ### Construct weak form

        dx_ = dx(degree=self.qdeg) if self.qdeg is not None else dx

        if self.ISREAL: # xz model plane

            ### CPO rate of change: d/dt s = rate (excluding advection)

            # NOTICE: for xz plane only k=0 parts contribute since the problem is always real-valued

            rate = []
            if ENABLE_LROT: rate += [dot(self.Mk_LROT[0], sr)]
            if ENABLE_CDRX: rate += [Lambda0*dot(self.Mk_CDRX[0], sr)]
            if ENABLE_REG:  rate += [dot(self.Mk_REG[0], sr)]
            if ENABLE_DDRX:
                snl  = sr if dt is None else self.s0 # state entering <D>: unknown (nonlinear) or previous (linearized)
                Davg = Constant(1/self.rnlm_iso[0]) * dot(self.Mk_DDRX_src[0], snl)[0] # <D> (Rathmann et al., 2025)
                rate += [Gamma0*(dot(self.Mk_DDRX_src[0], sr) - Davg*sr)]

            ### Strong-form residual: R = ds/dt + u.grad(s) - rate

            R = -sum(rate[1:], rate[0])
            if not STEADY: R += (sr-self.s0)/Constant(dt)
            sadv = sr if STEADY else Constant(self.theta)*sr + Constant(1-self.theta)*self.s0 # advected state
            if ADVEC:      R += dot(grad(sadv), u)

            ### Weak form

            F = inner(R, self.wr)*dx_

            ### Stabilization (poor-man's isotropic diffusion in real space)

            if self.realreg_type == 'uniform':
                nu_reg = Constant(self.realreg_nu) # regularization magnitude is spatially uniform
            elif self.realreg_type == 'local':
                h      = CellDiameter(self.mesh)
                unorm  = sqrt(dot(u, u) + Constant(np.finfo(float).eps))
                sigma  = 0 # fabric relaxation rate scale (not used)
                nu_reg = Constant(self.realreg_nu) * unorm**2/sqrt( (2*unorm/h)**2 + sigma**2 ) # realreg_nu = c (dimensionless)
                nu_reg += Constant(self.realreg_nu_min) # constant background in case velocities vanish
            else:
                raise ValueError('CPO.weakform(): "realreg_type" invalid')

            F += nu_reg * inner(grad(sr), grad(self.wr))*dx_

            ### Zero term so that rhs(F) is never empty (steady linear problem)

            F += Constant(0.0)*self.wr[0]*dx_

        else:
            raise ValueError('CPO.weakform(): modelplane != xz currently unsupported due to code restructuring')

        return F


    def ArrheniusActivation(self, u, T, A, Q):
        R = Constant(8.314) # gas constant (J/mol*K)
        D = sym(grad(u))
        epsE = sqrt((inner(D,D) + tr(D)**2)/2) # tr(D)**2 is the out-of-plane strain rate (incompressibility), as in mat3d()
        return project(epsE*Constant(A)*exp(-Constant(Q)/(R*(T+273.15))), self.R) # T is deg. C

    def LinearActivation(self, u, T, m, b):
        D = sym(grad(u))
        epsE = sqrt((inner(D,D) + tr(D)**2)/2) # tr(D)**2 is the out-of-plane strain rate (incompressibility), as in mat3d()
        rate = Constant(m)*T + Constant(b) # T is deg. C
        return project(epsE*conditional(gt(rate,0), rate, 0), self.R) # clipped at zero (rates cannot be negative)


    """
    HELPERS
    """


    def update_aux(self):

        ### Update nodal (numpy) state vectors and CPO eigenframe, needed by derived quantities

        # State
        sr_V, si_V = self.get_s_comp(self.V)
        self.rnlm_np = sr_V + 1j*si_V # [node,coef]
        self.nlm_np = reducedrep.rnlm_to_nlm_arr(self.rnlm_np, self.nlm_len)
        self.mi_np, self.lami_np = state.nlm_to_eig_arr(self.nlm_np, self.modelplane) # [node,i,xyz], [node,i]

        self.lami = [self.np_to_nodalbased(self.lami_np[:,ii])  for ii in range(3)]
        self.mi   = [self.np_to_nodalbased(self.mi_np[:,ii,:]) for ii in range(3)] # (m1,m2,m3) on CG1

        # nlm of elementwise (DG0) averaged state, order [element,coef] (xz model plane)
        if self.update_aux_elebased:
            sr_V0, si_V0 = self.get_s_comp(self.V0)
            nlm0 = reducedrep.rnlm_to_nlm_arr(sr_V0 + 1j*si_V0, self.nlm_len)
            mi0, lami0 = state.nlm_to_eig_arr(nlm0, self.modelplane) # [element,i,xyz], [element,i]
            self.nlm0_np = nlm0
            self.mi0_np  = mi0
            self.lami0 = [self.np_to_elebased(lami0[:,ii])  for ii in range(3)]
            self.mi0   = [self.np_to_elebased(mi0[:,ii,:]) for ii in range(3)] # (m1,m2,m3) on DG0


    def get_s_comp(self, V):
        # Real and imag parts of state vector on V (nodal: self.V, elementwise: self.V0) as numpy arrays, order [node,coef]
        sS = [self.s] if self.ISREAL else self.s.subfunctions # (sr,) or (sr, si)
        sV = [(s_ if V is self.V else project(s_, V, **self.kw_project)).dat.data_ro.reshape((-1, self.rnlm_len)).copy() for s_ in sS]
        return (sV[0], np.zeros_like(sV[0])) if self.ISREAL else tuple(sV) # (sr, si)

    def np_to_elebased(self, vals, fs=None):
        f = Function(fs if fs is not None else (self.R0 if vals.ndim==1 else self.U0))
        f.dat.data[:] = vals
        return f

    def np_to_nodalbased(self, vals, fs=None):
        FS = fs if fs is not None else (self.R if vals.ndim==1 else self.U)
        return self.np_to_elebased(vals, fs=FS)

    def to_numpy(self, field, dim=1):
        # Nodal (CG1) values; same node ordering as self.coords and self.triang (DG0 fields take the value of one of the adjoining elements, as compute_vertex_values() in FEniCS)
        fs = self.R if dim == 1 else (self.U if dim == 3 else VectorFunctionSpace(self.mesh, 'CG', 1, dim=dim))
        if isinstance(field, Function) and field.function_space().ufl_element() == fs.ufl_element():
            return field.dat.data_ro.copy()
        else:
            return Function(fs).interpolate(field).dat.data_ro.copy()

    def mat3d(self, D2):
        # Model-plane tensors D2[node,2,2] -> R^3 tensors D3[node,3,3] (tr=0, no out-of-plane shear); works for nodal and elementwise arrays
        return utils.mat3d_arr(D2, self.modelplane)


    """
    DERIVED QUANTITIES
    """


    def eigenframe(self, to_numpy=False, elebased=False):
        # Shorthand for easy getting eigenframe
        mi, lami = (self.mi0, self.lami0) if elebased else (self.mi, self.lami)
        return ([self.to_numpy(_, dim=3) for _ in mi], [self.to_numpy(_) for _ in lami]) if to_numpy else (mi, lami)

    def eigenframe_pointwise(self, *p, **kwargs):
        xf, yf = np.array(p[0], ndmin=1), np.array(p[1], ndmin=1) # (point num, x/y value)
        nlm = self._nlm_at(list(zip(xf,yf)), **kwargs) # (point num, nlm coefs)
        mi, lami = state.nlm_to_eig_arr(nlm, self.modelplane)
        return (mi, lami) if nlm.shape[0] > 1 else (mi[0], lami[0])

    def get_nlm(self, *p, xz2xy=False):
        # Extract CPO at point p (i.e., full-form nlm)
        return self._nlm_at([p], xz2xy=xz2xy)[0]

    def _nlm_at(self, pts, xz2xy=False):
        # Full-form nlm at list of points pts = [(x1,y1), (x2,y2), ...]
        ev = PointEvaluator(self.mesh, pts).evaluate(self.s)
        rnlm = ev + 0j if self.ISREAL else ev[0] + 1j*ev[1]
        nlm = reducedrep.rnlm_to_nlm_arr(np.array(rnlm, ndmin=2), self.nlm_len) # [point,coef]
        return np.array([state.rotate_nlm_xz2xy(nlm[pp]) for pp in range(nlm.shape[0])]) if xz2xy else nlm

    def pfJ(self, to_numpy=False, *args, **kwargs):
        J = self.np_to_nodalbased(state.pfJ_arr(self.nlm_np, *args, **kwargs))
        return self.to_numpy(J) if to_numpy else J
