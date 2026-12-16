# N. M. Rathmann <rathmann@nbi.ku.dk>, 2022-

"""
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
"""

#import code, copy # code.interact(local=locals())
import copy
import numpy as np
import matplotlib.tri as tri
from dolfin import *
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
        self.coords = copy.deepcopy(self.mesh.coordinates().reshape((-1, 2)).T)
        self.triang = tri.Triangulation(*self.coords, triangles=self.mesh.cells())
        
        self.ds = ds   if ds   is not None else Measure('ds', domain=self.mesh, subdomain_data=self.boundaries)
        self.n  = nvec if nvec is not None else FacetNormal(self.mesh)

        self.L = int(L) # spectral truncation
        self.lm, self.nlm_len = state.get_lm(self.L)
        self.rnlm_len = reducedrep.rnlm_lenvec[self.L]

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
        eletype, eleorder = ele

        # state space
        self.Rele = FiniteElement(eletype, self.mesh.ufl_cell(), eleorder)
        self.Vele = MixedElement([self.Rele]*self.rnlm_len) # note: a VectorElement is nothing but a MixedElement combining (multiplying) "dim" copies of a FiniteElement
        self.R = FunctionSpace(self.mesh, self.Rele) 
        self.V = FunctionSpace(self.mesh, self.Vele)
        self.numdofs = Function(self.R).vector().local_size() # for MPI support, get vector() size like this. Else could have used: numdofs = self.R.dim()
        self.dofs = range(self.numdofs)
        self.srng = range(self.rnlm_len)
        
        # vectors and tensors
        self.U = VectorFunctionSpace(self.mesh, *ele, dim=3) # for vectors
        self.U_assigner = FunctionAssigner(self.U, [self.R, self.R, self.R]) # for constructing vectors from their components
        self.G = TensorFunctionSpace(self.mesh, *ele, shape=(2,2)) # strain-rate and spin function space 
        self.T = TensorFunctionSpace(self.mesh, *ele, shape=(3,3))

        if self.ISREAL: # xz model plane
            self.Sele = self.Vele
            self.S = self.V
            self.dofs_re = np.array([ self.S.sub(ii).dofmap().dofs() for ii in self.srng ])
            # Test and trial functions
            self.sr = TrialFunction(self.S) # unknowns (real part of nlm coefs)
            self.wr = TestFunction(self.S)  # weight functions (real part of nlm coefs)
            self.sr_sub = split(self.sr)    # for easy access of each subelement
            self.wr_sub = split(self.wr)    # for easy access of each subelement
        else:
            self.Sele = MixedElement([self.Vele, self.Vele]) # real, imag components
            self.S = FunctionSpace(self.mesh, self.Sele)
            self.dofs_re = np.array([ self.S.sub(0).sub(ii).dofmap().dofs() for ii in self.srng ])
            self.dofs_im = np.array([ self.S.sub(1).sub(ii).dofmap().dofs() for ii in self.srng ])
            # Test and trial functions
            self.sr, self.si = TrialFunctions(self.S) # unknowns (real, imag part of nlm coefs)
            self.wr, self.wi = TestFunctions(self.S)  # weight functions (real, imag part of nlm coefs)
            self.wr_sub, self.wi_sub = split(self.wr), split(self.wi) # for easy access of each subelement of the mixed element (real, imag parts)

        # Solution containers
        self.s  = Function(self.S) # current solution
        self.s0 = Function(self.S) # previous solution
        
        # Dynamical matrices
        self.nlm_dummy = np.zeros((self.nlm_len))
        self.Mk_LROT     = [ [Function(self.V) for ii in self.srng] for ii in range(4) ] # index order: k = rr, ri, ir, ii
        self.Mk_DDRX_src = [ [Function(self.V) for ii in self.srng] for ii in range(4) ]
        self.Mk_DDRXGF   = [ [Function(self.V) for ii in self.srng] for ii in range(4) ]
        self.Mk_CDRX     = [ [Function(self.V) for ii in self.srng] for ii in range(4) ]
        self.Mk_REG      = [ [Function(self.V) for ii in self.srng] for ii in range(4) ]

        ### Function spaces: derived material quantities (*0)

        ele0 = ('DG',0) # DG0 is a tested safe element type for prescribing material properties in transient problems
        
        # state space
        self.R0 = FunctionSpace(self.mesh, *ele0)
        self.V0 = VectorFunctionSpace(self.mesh, *ele0, dim=int(self.rnlm_len))
        self.numdofs0 = self.R0.dim()
        self.dofs0 = np.arange(self.numdofs0)
        
        # vectors and tensors
        self.U0 = VectorFunctionSpace(self.mesh, *ele0, dim=3) # for vectors
        self.G0 = TensorFunctionSpace(self.mesh, *ele0, shape=(2,2))
        self.T0 = TensorFunctionSpace(self.mesh, *ele0, shape=(3,3))
        
        ### Solver config
        
        self.kw_project = kw_project # e.g., Athene and Roman suggest using kw_project=dict(solver_type="cg", preconditioner_type="amg")
        self.qdeg = 4 # None = use default
        self.rtolint = 1e-4
        self.linear_solver = 'gmres' # fastest tested are: gmres, bicgstab, tfqmr (note this is a non-symmetric system)
#        self.nlin_sp = dict(newton_solver={'linear_solver':'gmres', 'preconditioner':'none'}) # old version
        self.nlin_sp = {'nonlinear_solver': 'snes',
                          'snes_solver': {
                              'linear_solver': 'mumps',
                              'line_search': 'bt', # or 'l2', 'nleqerr'
                              'maximum_iterations': 30,
                              'relative_tolerance': self.rtolint, # is varied in nonlinear solver below
                              'absolute_tolerance': 1e-10,
                              'error_on_nonconvergence': False,
                              'report': True}}

    """ 
    CPO DYNAMICS
    """        

    def initialize(self, sr=None, si=None):

        ### Initialize uniform CPO field
        
        if sr is None: sr, si = self.rnlm_iso, self.rnlm_zero
        s = Function(self.S)
        if self.ISREAL:
            assign(s, project(Constant(sr), self.V, **self.kw_project)) # real part
        else:
            assign(s.sub(0), project(Constant(sr), self.V, **self.kw_project)) # real part
            assign(s.sub(1), project(Constant(si), self.V, **self.kw_project)) # imag part
        self.set_state(s)


    def set_state(self, s, interp=False):
    
        if interp:
            raise ValueError('CPO.set_state() supports only setting function space vars, not interpolating expressions or constants.')
        else:
            self.s.assign(s)
            self.s0.assign(s)
            self.update_aux()


    def set_BCs(self, sr, si, domids, domain=None):
    
        self.bcs = []
        if domain is None: domain = self.boundaries 
        for ii, did in enumerate(domids):
            if self.ISREAL:
                self.bcs += [DirichletBC(self.S, sr[ii], domain, did)] # real part
            else:
                self.bcs += [DirichletBC(self.S.sub(0), sr[ii], domain, did)] # real part
                self.bcs += [DirichletBC(self.S.sub(1), si[ii], domain, did)] # imag part
                
                
    def set_isotropic_BCs(self, domids, domain=None):

        ### Easy setting of isotropic boundary conditions

        sr = [Constant(self.rnlm_iso)]  * len(domids)
        si = [Constant(self.rnlm_zero)] * len(domids)
        self.set_BCs(sr, si, domids, domain=domain)


    def evolve(self, u, S, dt, iota=+1, Gamma0=None, GammaGF0=None, Lambda0=None, **kwargs):

        ### CPO solver, called to step CPO field forward in time by amount dt

        self.s0.assign(self.s) # current state must be set
        s = (self.sr,None) if self.ISREAL else (self.sr,self.si) # (sr, si)
        F = self.weakform(*s, u,S, dt, iota,Gamma0,GammaGF0,Lambda0, **kwargs)
        solve(lhs(F)==rhs(F), self.s, self.bcs, solver_parameters={'linear_solver':self.linear_solver})
        if dt is not None: self.update_aux() # if dt==None evolve() was called by solvesteady() and we let it update the numpy nodal states instead


    def solvesteady(self, u, S, iota=+1, Gamma0=None, GammaGF0=None, Lambda0=None, LROT_guess=False, pcont=3, realreg_nu_mul=1, **kwargs):

        ### Staedy state CPO solver (d/dt = 0)
   
        isLIN = Gamma0 is None
        dt = None # select steady problem

        if isLIN or LROT_guess:
        
            print('*** Solving linear problem %s'%('(for initial guess)' if (LROT_guess and (Gamma0 is not None)) else ''))
            
            self.evolve(u,S, dt, iota=iota, Gamma0=None, GammaGF0=GammaGF0, Lambda0=Lambda0, **kwargs) # solution stored in self.s 
            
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
                self.nlin_sp['snes_solver']['relative_tolerance'] = rtol
                print('::: cont. param. = %i%% w/ tol = %.1e'%(p*100,rtol))
                s = (self.s, None) if self.ISREAL else (self.s.sub(0), self.s.sub(1)) # real and imag parts of "s" (sr, si)
                F = self.weakform(*s, u,S, dt, iota, pk*Gamma0, GammaGF0, Lambda0, **kwargs)
                problem = NonlinearVariationalProblem(F, self.s, self.bcs, derivative(F, self.s))
                solver  = NonlinearVariationalSolver(problem)
                solver.parameters.update(self.nlin_sp)
                nit, conv = solver.solve()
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
        

    def weakform(self, sr,si, u,S, dt, iota,Gamma0,GammaGF0,Lambda0, ADVEC=True, D=None,W=None):
        
        ### Get UFL weak form
               
        ENABLE_LROT   = iota is not None
        ENABLE_DDRX   = (Gamma0 is not None) and (S is not None)
        ENABLE_DDRXGF = (GammaGF0 is not None) and (S is not None) # gradient flow (GF) version of DDRX
        ENABLE_CDRX   = Lambda0 is not None
        ENABLE_REG    = True
        STEADY        = (dt is None)
        
        ### Determine nodal strain-rate, spin and stress tensors
        
        if D is not None:
            # Nodal values are directly passed
            D3 = D.vector().get_local().reshape((-1, 3, 3))
            W3 = W.vector().get_local().reshape((-1, 3, 3))
            S3 = S.vector().get_local().reshape((-1, 3, 3))
        else:
            # Flattened tensors for per-node access
            Df = project( sym(grad(u)), self.G, **self.kw_project).vector()[:] # strain rate 
            Wf = project(skew(grad(u)), self.G, **self.kw_project).vector()[:] # spin
            Sf = project(S, self.G, **self.kw_project).vector()[:] # stress
            D3, W3, S3 = self.mat3d(Df), self.mat3d(Wf), self.mat3d(Sf) # in 3D for CPO problem (order [node,3,3])
            
        ### Construct dynamical operators (matrices) for each CPO process
        
        # Get the four (kk=1,2,3,4) real-value-decomposed, reduced-form CPO operators (M) at each node (index nn) as np arrays
        # Index order: Mk_*[kk,nn,i,j], where i,j dimensions are rnlm_len long
        lens = (self.nlm_len, self.rnlm_len)
        if ENABLE_LROT:   Mk_LROT     = reducedrep.Mk_LROT_arr(D3,W3,iota, *lens)
        if ENABLE_DDRX:   Mk_DDRX_src = reducedrep.Mk_DDRX_src_arr(S3, *lens)
        if ENABLE_DDRXGF: Mk_DDRXGF   = reducedrep.Mk_DDRXGF_arr(S3, *lens)
        if ENABLE_CDRX:   Mk_CDRX     = reducedrep.Mk_CDRX_arr(self.numdofs, *lens)
        if ENABLE_REG:    Mk_REG      = self.orireg_nu_mul*reducedrep.Mk_REG_arr(D3, *lens) if self.orireg_alt is None else reducedrep.Mk_REG0_arr(D3, *self.orireg_alt, *lens)
        
        # Populate entries of UFL matrices
        krng = range(1) if self.ISREAL else range(4) # ordering: rr, ri, ir, ii 
        for kk in krng: 
            for ii in self.srng:
                if ENABLE_LROT:   self.Mk_LROT[kk][ii].vector()[:]     = Mk_LROT[kk,:,ii,:].flatten()
                if ENABLE_DDRX:   self.Mk_DDRX_src[kk][ii].vector()[:] = Mk_DDRX_src[kk,:,ii,:].flatten()
                if ENABLE_DDRXGF: self.Mk_DDRXGF[kk][ii].vector()[:]   = Mk_DDRXGF[kk,:,ii,:].flatten()
                if ENABLE_CDRX:   self.Mk_CDRX[kk][ii].vector()[:]     = Mk_CDRX[kk,:,ii,:].flatten()
                if ENABLE_REG:    self.Mk_REG[kk][ii].vector()[:]      = Mk_REG[kk,:,ii,:].flatten()

        ### Construct weak form
        
        dx_ = dx(metadata={'quadrature_degree': self.qdeg}) if self.qdeg is not None else dx
        
        if self.ISREAL: # xz model plane
        
            ### CPO rate of change: d/dt s_i = rate_i (excluding advection)

            # NOTICE: for xz plane only k=0 parts contribute since the problem is always real-valued
     
            s, w = split(sr), self.wr_sub 
            rate = [0]*self.nlm_len
            if ENABLE_LROT:   rate = [rate[ii] + dot(self.Mk_LROT[0][ii], sr) for ii in self.srng]
            if ENABLE_CDRX:   rate = [rate[ii] + Lambda0*dot(self.Mk_CDRX[0][ii], sr) for ii in self.srng]
            if ENABLE_DDRXGF: rate = [rate[ii] + GammaGF0*dot(self.Mk_DDRXGF[0][ii], sr) for ii in self.srng]
            if ENABLE_REG:    rate = [rate[ii] + dot(self.Mk_REG[0][ii], sr) for ii in self.srng]
            if ENABLE_DDRX:
                snl  = sr if dt is None else self.s0 # state entering <D>: unknown (nonlinear) or previous (linearized)
                Davg = Constant(1/self.rnlm_iso[0]) * dot(self.Mk_DDRX_src[0][0], snl) # <D> (Rathmann et al., 2025)
                rate = [rate[ii] + Gamma0*(dot(self.Mk_DDRX_src[0][ii], sr) - Davg*s[ii]) for ii in self.srng]
     
            ### Strong-form residual: R_i = ds_i/dt + u.grad(s_i) - rate_i
     
            R = [-rate[ii] for ii in self.srng]
            if not STEADY: R = [R[ii] + (s[ii]-self.s0[ii])/Constant(dt) for ii in self.srng]
            sadv = sr if STEADY else Constant(self.theta)*sr + Constant(1-self.theta)*self.s0 # advected state
            if ADVEC: R = [R[ii] + dot(u, grad(sadv[ii])) for ii in self.srng]
     
            ### Weak form
     
            F = sum([R[ii]*w[ii] for ii in self.srng])*dx_
     
            ### Stabilization (poor-man's isotropic diffusion in real space)
     
            if self.realreg_type == 'uniform':
                nu_reg = Constant(self.realreg_nu) # regularization magnitude is spatially uniform
            elif self.realreg_type == 'local':
                print('local')
                h      = CellDiameter(self.mesh)
                unorm  = sqrt(dot(u, u) + DOLFIN_EPS)
                sigma  = 0 # fabric relaxation rate scale (not used)
                nu_reg = Constant(self.realreg_nu) * unorm**2/sqrt( (2*unorm/h)**2 + sigma**2 ) # realreg_nu = c (dimensionless)
                nu_reg += Constant(self.realreg_nu_min) # constant background in case velocities vanish
            else:
                raise ValueError('CPO.weakform(): "realreg_type" invalid')
                
            F += nu_reg * inner(grad(sr), grad(self.wr))*dx_
     
            ### Zero term so that rhs(F) is never empty (steady linear problem)
     
            F += Constant(0.0)*w[0]*dx_ 
                
        else:
            raise ValueError('CPO.weakform(): modelplane != xz currently unsupported due to code restructuring')
                        
#            ### OLD VERSION -- TO BE UPDATED FOR NEW API AT LATER STAGE
            
#            # Real space stabilization (Laplacian diffusion)
#            F  = Constant(self.realreg_nu) * inner(grad(sr), grad(self.wr))*dx # real part
#            F += Constant(self.realreg_nu) * inner(grad(si), grad(self.wi))*dx # imag part

#            # Time derivative
#            if dt is not None:
#                F += Constant(1/dt) * dot( (sr-self.s0.sub(0)), self.wr)*dx # real part
#                F += Constant(1/dt) * dot( (si-self.s0.sub(1)), self.wi)*dx # imag part

#            # Real space advection
#            if ADVEC:
#                F += dot(dot(u, nabla_grad(sr)), self.wr)*dx # real part
#                F += dot(dot(u, nabla_grad(si)), self.wi)*dx # imag part
#     
#            # Lattice rotation
#            if ENABLE_LROT:
#                Mrr_LROT, Mri_LROT, Mir_LROT, Mii_LROT = self.Mk_LROT # unpack for readability 
#                F += -sum([ (dot(Mrr_LROT[ii], sr) + dot(Mri_LROT[ii], si))*self.wr_sub[ii]*dx for ii in self.srng]) # real part
#                F += -sum([ (dot(Mir_LROT[ii], sr) + dot(Mii_LROT[ii], si))*self.wi_sub[ii]*dx for ii in self.srng]) # imag part
#            
#            # DDRX 
#            if ENABLE_DDRX:
#                raise ValueError('CPO(): DDRX evolution is not yet supported for modelplane=xy or yz')
#            
#            # Orientation space stabilization (hyper diffusion)
#            if ENABLE_REG:
#                Mrr_REG,  Mri_REG,  Mir_REG,  Mii_REG  = self.Mk_REG  # unpack for readability 
#                F += -Constant(self.orireg_nu_mul) * sum([ (dot(Mrr_REG[ii], sr) + dot(Mri_REG[ii], si))*self.wr_sub[ii]*dx for ii in self.srng]) # real part
#                F += -Constant(self.orireg_nu_mul) * sum([ (dot(Mir_REG[ii], sr) + dot(Mii_REG[ii], si))*self.wi_sub[ii]*dx for ii in self.srng]) # imag part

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

        R, U, ASSIGN = self.R, self.U, self.U_assigner
        
        # State
        sr_R, si_R = self.get_s_comp(R)
        self.rnlm_np = np.array([ sr_R[ii].vector()[:] + 1j*si_R[ii].vector()[:] for ii in self.srng ]).T
        self.nlm_np = reducedrep.rnlm_to_nlm_arr(self.rnlm_np, self.nlm_len)
        self.mi_np, self.lami_np = state.nlm_to_eig_arr(self.nlm_np, self.modelplane) # [node,i,xyz], [node,i]
       
        self.lami = [self.np_to_nodalbased(self.lami_np[:,ii]) for ii in range(3)]        

        self.mi = [Function(U) for _ in range(3)]
        mij = [Function(R) for _ in range(3)] # (mi)_j components of a given vector mi
        for ii in range(3): # loop over vectors (m1,m2,m3)
            for jj in range(3): # loop over vector components
                mij[jj].vector()[:] = self.mi_np[:,ii,jj] # [node,i,xyz]
            ASSIGN.assign(self.mi[ii], mij) # set vector components of mi


        # nlm of elementwise (DG0) averaged state, order [element,coef] (xz model plane)
        if self.update_aux_elebased:
            sr_R0, si_R0 = self.get_s_comp(self.R0)
            rnlm0 = np.array([ sr_R0[ii].vector()[:] + 1j*si_R0[ii].vector()[:] for ii in self.srng ]).T
            nlm0  = reducedrep.rnlm_to_nlm_arr(rnlm0, self.nlm_len)
            mi0, lami0 = state.nlm_to_eig_arr(nlm0, self.modelplane) # [element,i,xyz], [element,i]
            self.nlm0_np = nlm0
            self.mi0_np  = mi0
            self.lami0 = [self.np_to_elebased(lami0[:,ii]) for ii in range(3)]        
            self.mi0   = [self.np_to_elebased(mi0[:,ii,:]) for ii in range(3)] # (m1,m2,m3) on DG0        


    def get_s_comp(self, R):
        if self.ISREAL: sr_R, si_R = self.V2R(self.s, R), [project(Constant(0), R)]*self.rnlm_len # (sr_R, 0)
        else:           sr_R, si_R = self.V2R(self.s.sub(0), R), self.V2R(self.s.sub(1), R)       # (sr_R, si_R)        
        return (sr_R, si_R)

    def V2R(self, sV, R):
        sV_sub = sV.split()
        sR_sub = [project(sV_sub[ii], R, **self.kw_project) for ii in self.srng] 
        return sR_sub

    def np_to_elebased(self, vals, fs=None):
        f = Function(fs if fs is not None else (self.R0 if vals.ndim==1 else self.U0))
        f.vector().set_local(np.ascontiguousarray(vals).flatten())
        f.vector().apply('insert')
        return f    

    def np_to_nodalbased(self, vals, fs=None):
        #f = Function(self.R if fs is None else fs)
        #f.vector()[:] = vals
        #return f
        FS = fs if fs is not None else (self.R if vals.ndim==1 else self.U)
        return self.np_to_elebased(vals, fs=FS)

    def to_numpy(self, field, dim=1):
        field_np = field.compute_vertex_values(self.mesh)
        if dim > 1:
            n_verts = self.numdofs # self.mesh.num_vertices()
            field_np = field_np.reshape((dim, n_verts)).T # [N,3]
        return field_np

    def mat3d(self, D2):
        # Model-plane tensors D2[node,2,2] (or flattened) -> R^3 tensors D3[node,3,3] (tr=0, no out-of-plane shear); works for nodal and elementwise arrays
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
        nlm = np.array([self.get_nlm(xf[pp],yf[pp], **kwargs) for pp in range(len(xf))]) # (point num, nlm coefs)
        mi, lami = state.nlm_to_eig_arr(nlm, self.modelplane)
        return (mi, lami) if nlm.shape[0] > 1 else (mi[0], lami[0])

    def get_nlm(self, *p, xz2xy=False):    
        # Extract CPO at point p (i.e., full-form nlm)
        if self.ISREAL: rnlm = self.s(*p) + 0j
        else:           rnlm = self.s.sub(0)(*p) + 1j * self.s.sub(1)(*p)
        nlm = reducedrep.rnlm_to_nlm(rnlm, self.nlm_len) 
        return state.rotate_nlm_xz2xy(nlm) if xz2xy else nlm     

    def pfJ(self, to_numpy=False, *args, **kwargs):
        J = self.np_to_nodalbased(state.pfJ_arr(self.nlm_np, *args, **kwargs))
        return self.to_numpy(J) if to_numpy else J

