# N. M. Rathmann <rathmann@nbi.ku.dk>, 2026-

"""
SSA fabric memory solver for ice

Solves for the Damkohler number Da (accumulated effective strain in units of the adjustment strain, i.e. the number of memory e-foldings since inflow)
and the age A (time since inflow), which share the same transport operator:

    u.grad(Da) = epsE/estar   (steady SSA memory equation)
    u.grad(A)  = 1            (steady SSA age equation)

where u is the horizontal velocity, epsE the SSA effective strain rate, and estar the adjustment strain calculated node-wise by memory.adjstrain().
Accumulation/accretion dilution terms are neglected in both.
Discretized with CG1 elements and SUPG stabilization (plus optional isotropic diffusion), with Da and A prescribed on inflow boundaries.

The predicted memory can be tested against the fabric itself by solving for the response to a change of inflow fabric, see solve_fabric_fem().
"""

import pickle
import numpy as np
from tabulate import tabulate, SEPARATING_LINE
import matplotlib.pyplot as plt
from dolfin import *
from .ice import IceFabric
from .steadyCPO import steadyCPO
from .. import memory, reducedrep, state, utils

class Memory(steadyCPO):

    def __init__(self, domain=None):

        """
        domain: as for steadyCPO(); pass None to use solve_fem() with FEM inputs directly
        """

        if domain is not None: super().__init__(domain)

    """
    Solver
    """

    def solve(self, problem, numerics):

        """
        Solve on the mesh and velocity field produced by steadyCPO.preprocess(), and save solution to %s-mem-%s.pkl/.h5
        """

        mesh, boundaries, Q,Q2,V, coords,cells = self.get_mesh()
        u, *_ = self.feminputs(Q=Q, Q2=Q2, V=V)
        Da, estar, epsE = self.solve_fem(mesh, boundaries, Q, u, problem, numerics)
        age = self.solve_age_fem(mesh, boundaries, Q, u, problem, numerics)

        fout = '%s-mem-%s'%(self.exname, problem['name'])
        print('*** Saving solution to %s.pkl and %s.h5'%(fout, fout))
        with open('%s.pkl'%(fout), 'wb') as handle:
            pickle.dump([coords,cells] + [F.compute_vertex_values(mesh) for F in (Da, estar, epsE, age)], handle)
        f = HDF5File(MPI.comm_world, '%s.h5'%(fout), 'w')
        f.write(Da, '/Da')
        f.write(age, '/age')
        f.close()

    def solve_fem(self, mesh, boundaries, Q, u, problem, numerics):

        """
        Solve the steady SSA memory equation on Q (CG1) given the horizontal velocity u (m/s)

        problem:
            T       : temperature (deg. C); scalar or array of Q dof values
            Gamma0  : DDRX rate factor normalized by epsE, function of T (default: Richards et al., 2021)
            Lambda0 : CDRX rate factor normalized by epsE, function of T (default: Richards et al., 2021)
            nlm0    : initial (inherited) fabric state from which estar is calculated (default: isotropic); given in the xz model frame of steadyCPO (y vertical), and must be real in reduced form for the fast symmetric solver
            bcs     : list of (boundary id, Da) pairs; Da is imposed on these (inflow) boundaries
            bcs_age : list of (boundary id, age in yr) pairs for solve_age_fem() (default: age = 0 on the boundaries in bcs)
        numerics:
            L       : spectral truncation for estar
            nu      : isotropic diffusion (m^2/s) added to the SUPG-stabilized problem; 0 for pure SUPG
            umin    : velocity floor (m/s) in the SUPG parameter h/(2|u|)
            epsEmin : nodes with epsE <= epsEmin (1/s) are treated as undeforming (no forgetting)

        Returns (Da, estar, epsE) as functions on Q; estar = nan where undeforming, 100 where no e-folding is found for strains below 100
        """

        self.set_defaults(problem, numerics)

        print(tabulate([['Problem', problem['name']],
                        ['T (deg. C)', problem['T'] if np.isscalar(problem['T']) else 'field'],
                        ['Initial fabric', 'isotropic' if problem['nlm0'] is None else 'nlm0'],
                        ['BCs (id, Da)', problem['bcs']],
                        SEPARATING_LINE,
                        ['L', numerics['L']],
                        ['nu (m^2/s)', '%.1e'%(numerics['nu'])],
                        ['umin (m/yr)', '%.1e'%(self.ms2myr*numerics['umin'])],
                        ], headers=['Parameter', 'Value'], tablefmt="rst"))

        ### Adjustment strain and memory rate epsE/estar at nodes

        estar, epsE = self.adjstrain(Q, u, problem, numerics)
        rate = np.zeros(len(estar))
        I = estar > 0 # estar = NaN for undeforming nodes (no memory loss) and 0 if inflow fabric equals the ISS (rate undefined, set to zero)
        rate[I] = epsE[I]/estar[I]
        print('*** %i of %i nodes: no e-folding found for strains below 100 (estar set to 100)'%(np.sum(estar >= 100), len(estar)))

        F_estar, F_epsE, F_rate = Function(Q), Function(Q), Function(Q)
        F_estar.vector()[:], F_epsE.vector()[:], F_rate.vector()[:] = estar, epsE, rate

        ### Steady memory equation: u.grad(Da) = rate

        print('*** Solving steady memory equation')
        F_Da = self.solve_advection(mesh, boundaries, Q, u, F_rate, problem['bcs'], numerics)

        return (F_Da, F_estar, F_epsE)

    def solve_age_fem(self, mesh, boundaries, Q, u, problem, numerics):

        """
        Solve the steady SSA age equation u.grad(A) = 1 on Q (CG1) given the horizontal velocity u (m/s), with A = 0 on the inflow boundaries unless bcs_age is given
        A is the time since inflow (yr), to be compared with Da = int epsE/estar dt along the same trajectories; problem and numerics as for solve_fem()
        """

        self.set_defaults(problem, numerics)
        print('*** Solving steady age equation')
        return self.solve_advection(mesh, boundaries, Q, u, Constant(1/self.ms2myr), problem['bcs_age'], numerics) # source 1 yr/yr in the time unit of u

    def solve_advection(self, mesh, boundaries, Q, u, f, bcs, numerics):

        """
        Steady advection problem u.grad(phi) = f on Q (CG1), with phi prescribed on boundaries bcs = [(boundary id, value), ...]
        SUPG weak form, plus optional isotropic diffusion numerics['nu']
        """

        phi, w = TrialFunction(Q), TestFunction(Q)
        h = CellDiameter(mesh)
        tau = h/(2*sqrt(dot(u,u) + Constant(numerics['umin']**2))) # SUPG parameter (advection-dominated limit)
        wS = w + tau*dot(u, grad(w)) # SUPG test function
        a = dot(u, grad(phi))*wS*dx + Constant(numerics['nu'])*inner(grad(phi), grad(w))*dx
        L = f*wS*dx
        F = Function(Q)
        solve(a == L, F, [DirichletBC(Q, Constant(val), boundaries, bcid) for (bcid, val) in bcs])
        return F

    def solve_fabric_fem(self, mesh, boundaries, Q, u, nlm_old, nlm_new, times, problem, numerics):

        """
        Solve for the SSA fabric response to a change of inflow fabric at t = 0, given the steady horizontal velocity u (m/s), using IceFabric
        The initial state (t = 0) is the steady state for the inflow fabric nlm_old, and the inflow fabric is nlm_new for t > 0

        nlm_old, nlm_new : inflow fabrics on the boundaries in bcs, given in the xz model frame (y vertical) and real in reduced form (mirror symmetric about the xz plane)
                           nlm_new may be a function of time (yr) for a gradual change of inflow fabric
        times            : output times (yr) in increasing order, rounded to the nearest time step; np.inf gives the steady state for nlm_new
        problem          : T, Gamma0, Lambda0, bcs as for solve_fem() (only the boundary ids in bcs are used)
        numerics         : L, dt (time step, yr), and any IceFabric option such as realreg_nu and theta

        Returns fabric states nlm (time, node, coef) at Q dofs
        """

        self.set_defaults(problem, numerics)
        dt = numerics['dt']
        self.fab = IceFabric(mesh, boundaries, **numerics)
        self.fab.update_aux_elebased = False # not needed here
        dofs = vertex_to_dof_map(self.fab.R)[dof_to_vertex_map(Q)] # fab.R dof for each Q dof

        ### Rate factors (1/s) and stress

        T = np.broadcast_to(problem['T'], (Q.dim(),)).astype(float)
        def ratefactor(f):
            F = Function(Q)
            F.vector()[:] = np.broadcast_to(f(T), T.shape)
            return self.fab.LinearActivation(u, F, 1, 0) if np.any(F.vector()[:] > 0) else None # epsE*f(T)
        kw = dict(iota=1, Gamma0=ratefactor(problem['Gamma0']), Lambda0=ratefactor(problem['Lambda0']))
        S = sym(grad(u)) # stress is assumed coaxial to the strain rate (only its geometry matters)

        ### Solve

        def set_inflow(nlm):
            rnlm = reducedrep.nlm_to_rnlm(nlm, self.fab.rnlm_len)
            if np.amax(np.abs(np.imag(rnlm))) > 1e-10: raise ValueError('solve_fabric_fem(): inflow fabric must be mirror symmetric about the xz plane')
            bcids = [bcid for (bcid, _) in problem['bcs']]
            self.fab.set_BCs([Constant(np.real(rnlm))]*len(bcids), [Constant(0*np.real(rnlm))]*len(bcids), bcids)

        nlm_in = nlm_new if callable(nlm_new) else (lambda t: nlm_new)
        print('*** Solving for steady state before change of inflow fabric')
        set_inflow(nlm_old)
        self.fab.solvesteady(u, S, LROT_guess=True, **kw)

        sols, nn = [], 0 # nn is the number of time steps taken
        for t in times:
            if np.isinf(t):
                print('*** Solving for steady state after change of inflow fabric')
                set_inflow(nlm_in(t))
                self.fab.solvesteady(u, S, LROT_guess=True, **kw)
            else:
                print('*** Time stepping to t = %.1f yr with dt = %.2f yr'%(t, dt))
                while nn < np.rint(t/dt):
                    nn += 1
                    set_inflow(nlm_in(nn*dt))
                    self.fab.evolve(u, S, dt*self.ms2myr, **kw) # dt in seconds
            sols += [self.fab.nlm_np[dofs]]

        return np.array(sols)

    def set_defaults(self, problem, numerics):

        problem.setdefault('name',    'memory')
        problem.setdefault('T',       -20)
        problem.setdefault('Gamma0',  lambda T: utils.Gamma0_Richards21(None, T))
        problem.setdefault('Lambda0', lambda T: utils.Lambda0_Richards21(None, T))
        problem.setdefault('nlm0',    None)
        problem.setdefault('bcs',     [(1, 0)])
        problem.setdefault('bcs_age', [(bcid, 0) for (bcid, _) in problem['bcs']])
        numerics.setdefault('L',       10)
        numerics.setdefault('nu',      0)
        numerics.setdefault('umin',    1e-3/self.ms2myr) # 1 mm/yr
        numerics.setdefault('epsEmin', 1e-8/self.ms2myr) # 1e-8 1/yr
        numerics.setdefault('dt',      1) # yr

    def adjstrain(self, Q, u, problem, numerics, nchunk=1000):

        """
        Adjustment strain and SSA effective strain rate at Q dofs
        As for steadyCPO, the horizontal plane (x,y) is mapped to the model plane (x,z) with y vertical, so that D_yy = -(D_xx+D_zz) and memory.adjstrain() uses its fast symmetric form
        Stress is assumed coaxial to the strain rate (only its geometry matters)
        """

        Lij = np.array([[project(grad(u)[ii,jj], Q).vector()[:] for jj in range(2)] for ii in range(2)]) # (i,j,node)
        N = Lij.shape[-1]
        ugrad = np.zeros((N,3,3))
        ugrad[:,0::2,0::2] = np.moveaxis(Lij, -1, 0) # horizontal (x,y) -> model plane (x,z)
        ugrad[:,1,1] = -(ugrad[:,0,0] + ugrad[:,2,2]) # incompressibility (y vertical)
        D, W = (ugrad + np.swapaxes(ugrad,1,2))/2, (ugrad - np.swapaxes(ugrad,1,2))/2
        epsE = np.sqrt(np.einsum('nij,nij->n', D, D)/2)

        T = np.broadcast_to(problem['T'], (N,)).astype(float)
        Gamma0, Lambda0 = np.broadcast_to(problem['Gamma0'](T), (N,)), np.broadcast_to(problem['Lambda0'](T), (N,))
        nlm0 = state.nlm_iso(numerics['L']) if problem['nlm0'] is None else problem['nlm0']

        estar = np.full(N, np.nan)
        I = np.flatnonzero(epsE > numerics['epsEmin'])
        print('*** Calculating adjustment strain at %i nodes'%(len(I)))
        for ii in range(0, len(I), nchunk):
            Ic = I[ii:ii+nchunk]
            Dn, Wn = D[Ic]/epsE[Ic,None,None], W[Ic]/epsE[Ic,None,None] # normalized by effective strain rate
            estar[Ic] = memory.adjstrain_arr(nlm0, Dn,Wn,Dn, 1,Gamma0[Ic],0*Gamma0[Ic],Lambda0[Ic], 1)
            print('... %i of %i'%(min(ii+nchunk, len(I)), len(I)))

        return (estar, epsE)

    """
    AUX
    """

    def npmemory(self, probname):

        with open('%s-mem-%s.pkl'%(self.exname, probname), 'rb') as handle:
            return pickle.load(handle)

    def set_memory(self, probname):

        self.coords,self.cells, self.Da,self.estar,self.epsE_mem,self.age = self.npmemory(probname)
        self.triang = self.get_triang(self.coords, self.cells, mapscale=self.mapscale)

    """
    Plotting
    """

    def plot_memory(self, problem, figsize=(5,5), boundaries=True, mesh=False, kw_Da={}, kw_estar={}, kw_age={}):

        self.set_inputs()
        self.set_memory(problem['name'])
        kw_setupaxis = dict(boundaries=boundaries, mesh=mesh)

        fig, ax = self.newfig(figsize=figsize)
        legh, legt = self.setupaxis(ax, **kw_setupaxis)
        ax.legend(legh, legt, **self.kw_leg)
        self.plot_Da(ax, **kw_Da)
        self.savefig(fig, '%s-mem-%s-Da.png'%(self.exname, problem['name']))

        fig, ax = self.newfig(figsize=figsize)
        legh, legt = self.setupaxis(ax, **kw_setupaxis)
        ax.legend(legh, legt, **self.kw_leg)
        self.plot_estar(ax, **kw_estar)
        self.savefig(fig, '%s-mem-%s-estar.png'%(self.exname, problem['name']))

        fig, ax = self.newfig(figsize=figsize)
        legh, legt = self.setupaxis(ax, **kw_setupaxis)
        ax.legend(legh, legt, **self.kw_leg)
        self.plot_age(ax, **kw_age)
        self.savefig(fig, '%s-mem-%s-age.png'%(self.exname, problem['name']))

    def plot_Da(self, ax, kw_cb=dict(label=r'$\leftarrow$ inherited \quad $\mathrm{Da}$ \quad adjusted $\rightarrow$' if plt.rcParams['text.usetex'] else r'$\leftarrow$ inherited   $\mathrm{Da}$   adjusted $\rightarrow$'), kw_cax=dict(), \
                    kw_tcf=dict(cmap='PRGn_r', levels=np.logspace(-1, 1, 17), norm='log', extend='both')):

        """
        Da < 1 green (inherited fabric), Da > 1 purple (adjusted fabric), white at Da = 1
        """

        return self.plot_generic(ax, np.maximum(self.Da, 1e-6), kw_tcf=kw_tcf, kw_cb=kw_cb, kw_cax=kw_cax) # Da = 0 on inflow boundaries

    def plot_estar(self, ax, kw_cb=dict(label=r'$\epsilon_*$'), kw_cax=dict(), \
                    kw_tcf=dict(cmap='OrRd', levels=np.arange(0, 1.5+.01, 0.1), extend='max')):

        return self.plot_generic(ax, np.where(self.estar > 0, self.estar, 1e3), kw_tcf=kw_tcf, kw_cb=kw_cb, kw_cax=kw_cax) # undeforming nodes shown as large estar

    def plot_age(self, ax, kw_cb=dict(label=r'Age (yr)'), kw_cax=dict(), \
                    kw_tcf=dict(cmap='Blues', levels=np.logspace(1, 4, 13), norm='log', extend='both')):

        return self.plot_generic(ax, np.maximum(self.age, 1e-6), kw_tcf=kw_tcf, kw_cb=kw_cb, kw_cax=kw_cax) # age = 0 on inflow boundaries
