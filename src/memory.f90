! N. M. Rathmann <rathmann@nbi.ku.dk>, 2026-

! Fabric memory: infinite-strain solution (ISS) and adjustment strain for a steady flow regime, both derived from the exact solution of the fabric model

module memory

    use constants
    use state
    use dynamics
    use reducedrep

    implicit none

    real(kind=dp), parameter, private :: wl(0:4) = (/0.0d0, 0.0d0, 16*Pi/35, 0.0d0, 32*Pi/315/) ! |Delta a4|^2 = sum_l wl(l) sum_m |Delta n_l^m|^2 (Frobenius norm)

contains

    !---------------------------------
    ! INFINITE-STRAIN SOLUTION
    !---------------------------------

    subroutine eigA(eps,omg,tau, iota,Gamma0,Lambda0, nu, L, sym, lam,V,k1) ! nopy

        ! Eigenpairs (lam, V) of the state-independent operator A = M_LROT + Gamma0*M_DDRX_src + Lambda0*M_CDRX + nu*M_REG, and the index k1 of the ISS
        ! A acts on x = real(rnlm) if the problem is mirror symmetric about the xz plane (no xy or yz components of eps, omg, tau, and a real state in reduced form; e.g. SSA with y vertical),
        ! and on x = nlm otherwise

        implicit none

        real(kind=dp), intent(in)                  :: eps(3,3), omg(3,3), tau(3,3) ! strain rate, spin, deviatoric stress
        real(kind=dp), intent(in)                  :: iota, Gamma0, Lambda0, nu
        integer, intent(in)                        :: L
        logical, intent(inout)                     :: sym ! in: real state in reduced form; out: x = real(rnlm) used
        complex(kind=dp), allocatable, intent(out) :: lam(:), V(:,:)
        integer, intent(out)                       :: k1
        complex(kind=dp)                           :: nlm((L+1)*(L+2)/2), M((L+1)*(L+2)/2,(L+1)*(L+2)/2) ! nlm_lenvec(L) not allowed by f2py
        real(kind=dp)                              :: Mk(4,(L+2)*(L+2)/4,(L+2)*(L+2)/4), vl(1,1) ! rnlm_lenvec(L) not allowed by f2py
        complex(kind=dp)                           :: cvl(1,1)
        real(kind=dp), allocatable                 :: K(:,:), VR(:,:), wr(:), wi(:), work(:)
        complex(kind=dp), allocatable              :: cwork(:)
        integer                                    :: n, kk, inf

        ! Mirror symmetry (y -> -y) of the flow
        sym = sym .and. maxval(abs([eps(1,2),eps(2,3),omg(1,2),omg(2,3)])) <= 1.0d-12*maxval(abs(eps)) &
                  .and. maxval(abs([tau(1,2),tau(2,3)])) <= 1.0d-12*maxval(abs(tau))

        ! Operator A acting on nlm; the state passed is a dummy since all operators in A are state independent
        nlm = 0.0d0
        nlm(1) = snorm
        M = M_LROT(nlm, eps,omg, iota) + Lambda0*M_CDRX(nlm) + nu*M_REG(nlm, eps)
        if (Gamma0 > 0.0d0) M = M + Gamma0*M_DDRX_src(nlm, tau)

        if (sym) then
            ! Real block Mrr of A acting on real(rnlm) (reducedrep.f90); the imaginary parts decouple and vanish for real states
            n = rnlm_lenvec(L)
            Mk = reduce_M(M, n)
            allocate(K(n,n), VR(n,n), wr(n), wi(n), work(4*n), lam(n), V(n,n))
            K = Mk(1,:,:)
            call dgeev('N','V', n, K, n, wr, wi, vl, 1, VR, n, work, size(work), inf)
            ! Complex eigenpairs: a conjugate pair is stored as consecutive columns p, q of VR, with eigenvectors p +/- i*q
            lam = cmplx(wr, wi, kind=dp)
            V = VR
            do kk = 1,n-1
                if (wi(kk) > 0.0d0) then
                    V(:,kk)   = cmplx(VR(:,kk), VR(:,kk+1), kind=dp)
                    V(:,kk+1) = conjg(V(:,kk))
                end if
            end do
        else
            ! Full complex operator
            n = size(nlm)
            allocate(cwork(2*n), work(2*n), lam(n), V(n,n))
            call zgeev('N','V', n, M, n, lam, cvl, 1, V, n, cwork, size(cwork), work, inf)
        end if
        if (inf /= 0) stop 'specfab error: eigA(): eigendecomposition failed'

        ! ISS: leading mode among those with an isotropic (l=0) component, which excludes spurious modes of the truncated operator
        k1 = maxloc(real(lam), 1, mask=abs(V(1,:)) > 1.0d-8)
    end

    function nlm_ISS(eps,omg,tau, iota,Gamma0,Lambda0, nu, L) result(nlm)

        ! Infinite-strain solution (ISS), i.e. the fixed point of the fabric model for a steady flow regime
        ! Since the nonlinear DDRX sink is parallel to the state, the ISS is the leading eigenvector of A (see eigA()), normalized so that n_0^0 = 1/sqrt(4*Pi)
        ! 
        ! NOTICE: Only the geometry of tau matters (M_DDRX_src is scale invariant in tau); nu multiplies the calibrated regularization (nu=1 is default)

        implicit none

        real(kind=dp), intent(in)     :: eps(3,3), omg(3,3), tau(3,3) ! strain rate, spin, deviatoric stress
        real(kind=dp), intent(in)     :: iota, Gamma0, Lambda0, nu
        integer, intent(in)           :: L
        complex(kind=dp)              :: nlm((L+1)*(L+2)/2) ! nlm_lenvec(L) not allowed by f2py
        complex(kind=dp), allocatable :: lam(:), V(:,:)
        logical                       :: sym
        integer                       :: k1

        sym = .true. ! the ISS of a mirror-symmetric flow is real in reduced form
        call eigA(eps,omg,tau, iota,Gamma0,Lambda0, nu, L, sym, lam,V,k1)

        if (sym) then
            nlm = rnlm_to_nlm(cmplx(snorm*real(V(:,k1)/V(1,k1)), 0.0d0, kind=dp), size(nlm))
        else
            nlm = snorm*V(:,k1)/V(1,k1)
        end if
    end

    !---------------------------------
    ! ADJUSTMENT STRAIN
    !---------------------------------

    function adjstrain(nlm0, eps,omg,tau, iota,Gamma0,Lambda0, nu) result(estar)

        ! Adjustment strain: smallest strain e where the remaining memory R(e) = |a4(e)-a4_ISS| / |a4(0)-a4_ISS| = exp(-1) (Frobenius norms), starting from nlm0 (truncation L >= 4)
        ! R(e) follows from the exact solution of the fabric model for a steady flow regime,
        !   nlm(e) = exp(e*A).nlm0 / (sqrt(4*Pi)*[exp(e*A).nlm0]_1),
        ! which holds because the nonlinear DDRX sink is parallel to the state (it only renormalizes the solution of the linear problem)
        ! Returns 0 if a4(0) = a4_ISS (nothing to forget), and emax if no e-folding is found for e < emax (a lower bound, i.e., memory is effectively never lost)
        ! 
        ! NOTICE: e is effective strain if eps and omg are normalized by the effective strain rate, and Gamma0 and Lambda0 are the corresponding normalized rate factors
        ! NOTICE: Only the geometry of tau matters (M_DDRX_src is scale invariant in tau); nu multiplies the calibrated regularization (nu=1 is default)

        implicit none

        complex(kind=dp), intent(in)  :: nlm0(:) ! initial state
        real(kind=dp), intent(in)     :: eps(3,3), omg(3,3), tau(3,3) ! strain rate, spin, deviatoric stress
        real(kind=dp), intent(in)     :: iota, Gamma0, Lambda0, nu
        real(kind=dp)                 :: estar
        complex(kind=dp), allocatable :: rnlm0(:), lam(:), V(:,:), Vc(:,:), c(:), x4_ISS(:)
        real(kind=dp), allocatable    :: w4(:)
        integer, allocatable          :: ipiv(:)
        real(kind=dp)                 :: da0, e0, e1, em
        real(kind=dp), parameter      :: de = 1.0d-2, emax = 1.0d2, tol = 1.0d-8 ! marching step, max strain searched, bisection tolerance
        integer                       :: L, n, n4, k1, inf
        logical                       :: sym

        ! Eigendecomposition of A, acting on x = real(rnlm) if the problem is mirror symmetric, else on x = nlm (see eigA())
        L = nlmlen_to_L(size(nlm0))
        if (L < 4) stop 'specfab error: adjstrain(): nlm0 must be truncated at L >= 4'
        rnlm0 = nlm_to_rnlm(nlm0, rnlm_lenvec(L))
        sym = maxval(abs(aimag(rnlm0))) <= 1.0d-12*abs(rnlm0(1))
        call eigA(eps,omg,tau, iota,Gamma0,Lambda0, nu, L, sym, lam,V,k1)
        n = size(lam)

        ! Modal amplitudes c of the initial state, V.c = x0
        allocate(Vc(n,n), c(n), ipiv(n))
        Vc = V
        if (sym) then
            c = real(rnlm0)
        else
            c = nlm0
        end if
        call zgesv(n, 1, Vc, n, ipiv, c, n, inf)
        if (inf /= 0) stop 'specfab error: adjstrain(): zgesv() failed'

        ! The l<=4 components of x (the first n4), which determine a4, and their weights in |Delta a4|^2
        ! In reduced form, the factor 2 for m>0 accounts for the m<0 modes
        if (sym) then
            n4 = rnlm_lenvec(4)
            allocate(w4(n4))
            w4 = wl(rlm(1,1:n4)) * merge(2, 1, rlm(2,1:n4) > 0)
        else
            n4 = L4len
            allocate(w4(n4))
            w4 = wl(lm(1,1:n4))
        end if

        ! Initial departure from the ISS
        estar = 0.0d0
        allocate(x4_ISS(n4))
        x4_ISS = snorm*V(1:n4,k1)/V(1,k1)
        da0 = departure(0.0d0, lam,V(1:n4,:),c,k1, w4,x4_ISS)
        if (da0 < 1.0d-12) return

        ! March in steps of de until R < exp(-1)
        e0 = 0.0d0
        do while (departure(e0+de, lam,V(1:n4,:),c,k1, w4,x4_ISS)/da0 > exp(-1.0d0))
            e0 = e0 + de
            if (e0 > emax) then
                estar = emax
                return
            end if
        end do

        ! Refine the first e-folding by bisection within [e0, e0+de]
        e1 = e0 + de
        do while (e1-e0 > tol)
            em = (e0+e1)/2
            if (departure(em, lam,V(1:n4,:),c,k1, w4,x4_ISS)/da0 > exp(-1.0d0)) then
                e0 = em
            else
                e1 = em
            end if
        end do
        estar = (e0+e1)/2
    end

    function departure(e, lam,V4,c,k1, w4,x4_ISS) result(da) ! nopy

        ! Departure |a4(e)-a4_ISS| of the exact solution at strain e, from the l<=4 components of x
        ! V4 holds the l<=4 rows of V (first row is l=0), and c the modal amplitudes of the initial state

        implicit none

        real(kind=dp), intent(in)    :: e, w4(:)
        complex(kind=dp), intent(in) :: lam(:), V4(:,:), c(:), x4_ISS(:)
        integer, intent(in)          :: k1
        real(kind=dp)                :: da
        complex(kind=dp)             :: u(size(V4,1)), ce(size(c))

        ce = c*exp((lam-lam(k1))*e) ! modal amplitudes at strain e, without the factor exp(lam(k1)*e), which cancels upon normalization (avoids overflow)
        u = matmul(V4, ce) ! exp(e*A).x0 up to the same factor
        da = sqrt(sum(w4*abs(snorm*u/u(1) - x4_ISS)**2))
    end

    function adjstrain_arr(nlm0, eps,omg,tau, iota,Gamma0,Lambda0, nu) result(estar)

        ! adjstrain() for many nodes sharing the initial state nlm0

        implicit none

        complex(kind=dp), intent(in) :: nlm0(:) ! initial state
        real(kind=dp), intent(in)    :: eps(:,:,:), omg(:,:,:), tau(:,:,:) ! (node,3,3)
        real(kind=dp), intent(in)    :: iota, Gamma0(:), Lambda0(:), nu ! Gamma0, Lambda0 per node
        real(kind=dp)                :: estar(size(eps,1))
        integer                      :: nn

        do nn = 1,size(eps,1)
            estar(nn) = adjstrain(nlm0, eps(nn,:,:),omg(nn,:,:),tau(nn,:,:), iota,Gamma0(nn),Lambda0(nn), nu)
        end do
    end

end module memory
