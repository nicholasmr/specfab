! N. M. Rathmann <rathmann@nbi.ku.dk>, 2019-

module dynamics  

    use constants
    use tensorprod
    use irrep
    use state

    implicit none 

    integer, private :: ii,jj,kk,ll,mm

    ! Static fabric operators 
    real(kind=dp), parameter :: M_LAPL_diag(nlm_lenmax) = [( (-ll*(ll+1),mm=-ll,ll), ll=0,Lcapmax,2 )] ! diagonal entries of Laplacian diffusion operator

    ! Coupling tensors Gjki, Pijk, Qijk: nonzero entries are hardcoded, dense tensors are filled once by build_couplingtensors()
    include "include/couplingtensors__head.inc"
    logical, private :: isinit = .false.
    
contains

    !---------------------------------
    ! INIT
    !---------------------------------

    subroutine build_couplingtensors()
        implicit none
        if (isinit) return
        call scatter(Gjki, size(Gjki), Gjki_idx, Gjki_val)
        call scatter(Pijk, size(Pijk), Pijk_idx, Pijk_val)
        call scatter(Qijk, size(Qijk), Qijk_idx, Qijk_val)
        isinit = .true.
    end

    subroutine scatter(A, n, idx, val) ! nopy
        implicit none
        integer, intent(in)        :: n, idx(:)
        real(kind=dp), intent(in)  :: val(:)
        real(kind=dp), intent(out) :: A(n) ! flat (column-major) view of dense tensor
        A = 0.0d0
        A(idx) = val
    end
    
    !---------------------------------
    ! FABRIC
    !---------------------------------

    function M_CROT(nlm, omg) result(M)

        ! Lattice co-rotation operator (CROT)

        implicit none

        complex(kind=dp), intent(in) :: nlm(:) ! dummy for now
        real(kind=dp), intent(in)    :: omg(3,3)
        complex(kind=dp)             :: M(size(nlm),size(nlm))
        complex(kind=dp)             :: hk(L1len) ! c-axis velocity field coefficients
        integer                      :: nlm_len

        nlm_len = size(nlm)
        hk = potential_CROT(omg)
        
        M = 0.0d0
        do kk = 1,size(hk)
            M = M + i*hk(kk)*Qijk(:nlm_len, :nlm_len, kk) ! CROT (Qijk is imaginary but stored as real, so multiply by complex unit "i")
        end do
    end

    function M_SROT(nlm, eps, iota) result(M)

        ! Lattice strain-induced rotation (SROT)

        implicit none

        complex(kind=dp), intent(in) :: nlm(:) ! dummy for now
        real(kind=dp), intent(in)    :: eps(3,3)
        real(kind=dp), intent(in)    :: iota
        complex(kind=dp)             :: M(size(nlm),size(nlm))
        complex(kind=dp)             :: uk(L2len) ! c-axis velocity field coefficients
        integer                      :: nlm_len

        nlm_len = size(nlm)
        uk = potential_SROT(eps)

        M = 0.0d0
        do kk = 1,size(uk)
            M = M + iota*uk(kk)*Pijk(:nlm_len, :nlm_len, kk) ! SROT
        end do
    end

    function M_LROT(nlm, eps,omg, iota) result(M)

        ! Lattice rotation operator: LROT = CROT + SROT

        implicit none

        complex(kind=dp), intent(in) :: nlm(:) ! dummy for now
        real(kind=dp), intent(in)    :: eps(3,3), omg(3,3)
        real(kind=dp), intent(in)    :: iota
        complex(kind=dp)             :: M(size(nlm),size(nlm))

        M = M_CROT(nlm, omg) + M_SROT(nlm, eps, iota)
    end
    
    function M_DDRX(nlm, tau) result(M)

        ! Discontinuous DRX operator (nucleation and migration recrystalization)
        
        ! NOTICE: This is Gamma/Gamma0. The caller must multiply by an appropriate DDRX rate factor, Gamma0(T,tau,eps,...)
        
        implicit none

        complex(kind=dp), intent(in) :: nlm(:)
        real(kind=dp), intent(in)    :: tau(3,3)
        complex(kind=dp)             :: M(size(nlm),size(nlm))
        real(kind=dp)                :: evD

        M = M_DDRX_src(nlm, tau)
        evD = ev_deformability(nlm, tau)
        
        do ii = 1,size(nlm)
            M(ii,ii) = M(ii,ii) - evD ! subtract nonlinear sink
        end do
    end

    function M_DDRX_src(nlm, tau) result(M)

        ! DDRX source term

        implicit none

        complex(kind=dp), intent(in) :: nlm(:) ! dummy for now
        real(kind=dp), intent(in)    :: tau(3,3)
        complex(kind=dp)             :: M(size(nlm),size(nlm))
        complex(kind=dp)             :: dk(L4len)
        integer                      :: nlm_len

        nlm_len = size(nlm)
        dk = deformability(tau)
        
        M = 0.0d0
        do ii = 1,nlm_len
            M(ii,:) = matmul(Gjki(:nlm_len, :, ii), dk)
        end do
    end
    
    function M_DDRXGF(nlm, tau) result(M)

        ! Gradient flow version of discontinuous DRX operator

        implicit none

        complex(kind=dp), intent(in) :: nlm(:) ! dummy for now
        real(kind=dp), intent(in)    :: tau(3,3)
        complex(kind=dp)             :: M(size(nlm),size(nlm))
        complex(kind=dp)             :: uk(L4len) ! c-axis velocity field coefficients
        integer                      :: nlm_len

        nlm_len = size(nlm)
        uk = potential_DDRX(tau)

        M = 0.0d0
        do kk = 1,size(uk)
            M = M + uk(kk)*Pijk(:nlm_len, :nlm_len, kk)
        end do
    end
    
    function M_CDRX(nlm) result(M)

        ! Continuous DRX (polygonization)
        
        ! NOTICE: This gives the unscaled effect of CDRX. The caller must multiply by an appropriate CDRX rate factor, Lambda_0(T,tau,eps,...)

        implicit none
        
        complex(kind=dp), intent(in) :: nlm(:) ! dummy for now
        real(kind=dp)                :: M(size(nlm),size(nlm))

        M = 0.0d0
        do ii = 1,size(nlm) 
            M(ii,ii) = M_LAPL_diag(ii) ! Laplacian
        end do  
    end
    
    function M_REG(nlm, eps) result(M)

        ! Regularization modeled as a spectrally sharpened Laplacian (hyper diffusion).
        ! Strength (nu) and sharpness (expo) values are OPTIMIZED for. 
        
        implicit none
        
        complex(kind=dp), intent(in) :: nlm(:) ! dummy for now
        real(kind=dp), intent(in)    :: eps(3,3)
        integer                      :: Lcap
        real(kind=dp)                :: M(size(nlm),size(nlm)), nu, expo
        
        Lcap = nlmlen_to_L(size(nlm))
        include "include/regcalib.inc"
        M = M_REG0(nlm, eps, nu, expo)
    end
    
    function M_REG0(nlm, eps, nu, expo) result(M)

        ! Regularization modeled as a spectrally sharpened Laplacian (hyper diffusion).
        ! Strength (nu) and sharpness (expo) are provided by user.
        
        implicit none
        
        complex(kind=dp), intent(in) :: nlm(:) ! dummy for now
        real(kind=dp), intent(in)    :: eps(3,3), nu, expo
        real(kind=dp)                :: M(size(nlm),size(nlm)), ratemag, Lnorm
        
        Lnorm = M_LAPL_diag(size(nlm)) ! normalize by L*(L+1) to ensure =1 for modes l=L
        M = 0.0d0
        do ii = 1,size(nlm) 
            M(ii,ii) = -abs(M_LAPL_diag(ii)/Lnorm)**expo 
        end do
        ratemag = nu * norm2(reshape(eps,[size(eps)])) ! nu * ||eps||
        M = ratemag*M
    end
    
    !---------------------------------
    ! EXACT SOLUTION
    !---------------------------------

    function M_linsum(nlm, eps,omg,tau, iota,Gamma0,GammaGF0,Lambda0, nu) result(M)

        ! Sum of the linear (state independent) fabric operators times their rate factors, so that the fabric model is d(nlm)/dt = M_linsum.nlm - Gamma0*<D>*nlm
        ! The nonlinear DDRX sink, Gamma0*<D>, is thus not included

        ! NOTICE: M_LROT is always included since it has no rate factor: iota may be zero (rigid rotation only) or negative (e.g. olivine slip directions)

        implicit none

        complex(kind=dp), intent(in) :: nlm(:) ! dummy for now
        real(kind=dp), intent(in)    :: eps(3,3), omg(3,3), tau(3,3) ! strain rate, spin, deviatoric stress
        real(kind=dp), intent(in)    :: iota, Gamma0, GammaGF0, Lambda0, nu ! nu multiplies the calibrated regularization (nu=1 is default)
        complex(kind=dp)             :: M(size(nlm),size(nlm))

        M = M_LROT(nlm, eps,omg, iota)
        if (Gamma0   > 0.0d0) M = M + Gamma0*M_DDRX_src(nlm, tau)
        if (GammaGF0 > 0.0d0) M = M + GammaGF0*M_DDRXGF(nlm, tau)
        if (Lambda0  > 0.0d0) M = M + Lambda0*M_CDRX(nlm)
        if (nu       > 0.0d0) M = M + nu*M_REG(nlm, eps)
    end

    function nlm_exact_effstrain(nlm0, effstrain, eps,omg,tau, iota,Gamma0,GammaGF0,Lambda0, nu) result(nlm)

        ! Exact solution of the fabric model at the effective strains "effstrain", starting from nlm0, for constant eps, omg, tau and rate factors

        implicit none

        complex(kind=dp), intent(in) :: nlm0(:)
        real(kind=dp), intent(in)    :: effstrain(:) ! targets
        real(kind=dp), intent(in)    :: eps(3,3), omg(3,3), tau(3,3)
        real(kind=dp), intent(in)    :: iota, Gamma0, GammaGF0, Lambda0, nu
        complex(kind=dp)             :: nlm(size(effstrain),size(nlm0)) ! (target, nlm)

        nlm = reshape(nlm_exact_effstrain_arr(reshape(nlm0,[1,size(nlm0)]), effstrain, eps,omg,tau, iota,Gamma0,GammaGF0,Lambda0, nu), shape(nlm))
    end

    function nlm_exact_effstrain_arr(nlm0, effstrain, eps,omg,tau, iota,Gamma0,GammaGF0,Lambda0, nu) result(nlm)

        ! nlm_exact_effstrain() for many initial states subject to the same conditions

        implicit none

        complex(kind=dp), intent(in) :: nlm0(:,:) ! (state, nlm)
        real(kind=dp), intent(in)    :: effstrain(:)
        real(kind=dp), intent(in)    :: eps(3,3), omg(3,3), tau(3,3)
        real(kind=dp), intent(in)    :: iota, Gamma0, GammaGF0, Lambda0, nu
        complex(kind=dp)             :: nlm(size(nlm0,1),size(effstrain),size(nlm0,2)) ! (state, target, nlm)
        real(kind=dp)                :: epsE

        epsE = sqrt(sum(eps*eps)/2) ! effective strain rate
        if (epsE <= 0.0d0) stop 'specfab error: nlm_exact_effstrain_arr(): effective strain rate is zero'
        nlm = nlm_expm(nlm0, effstrain, M_linsum(nlm0(1,:), eps,omg,tau, iota,Gamma0,GammaGF0,Lambda0, nu)/epsE)
    end

    function nlm_exact(nlm0, t, eps,omg,tau, iota,Gamma0,GammaGF0,Lambda0, nu) result(nlm)

        ! Exact solution of the fabric model at the times "t", starting from nlm0 at t=0, for constant eps, omg, tau and rate factors

        implicit none

        complex(kind=dp), intent(in) :: nlm0(:)
        real(kind=dp), intent(in)    :: t(:) ! targets
        real(kind=dp), intent(in)    :: eps(3,3), omg(3,3), tau(3,3)
        real(kind=dp), intent(in)    :: iota, Gamma0, GammaGF0, Lambda0, nu
        complex(kind=dp)             :: nlm(size(t),size(nlm0)) ! (target, nlm)

        nlm = reshape(nlm_exact_arr(reshape(nlm0,[1,size(nlm0)]), t, eps,omg,tau, iota,Gamma0,GammaGF0,Lambda0, nu), shape(nlm))
    end

    function nlm_exact_arr(nlm0, t, eps,omg,tau, iota,Gamma0,GammaGF0,Lambda0, nu) result(nlm)

        ! nlm_exact() for many initial states subject to the same conditions

        implicit none

        complex(kind=dp), intent(in) :: nlm0(:,:) ! (state, nlm)
        real(kind=dp), intent(in)    :: t(:)
        real(kind=dp), intent(in)    :: eps(3,3), omg(3,3), tau(3,3)
        real(kind=dp), intent(in)    :: iota, Gamma0, GammaGF0, Lambda0, nu
        complex(kind=dp)             :: nlm(size(nlm0,1),size(t),size(nlm0,2)) ! (state, target, nlm)

        nlm = nlm_expm(nlm0, t, M_linsum(nlm0(1,:), eps,omg,tau, iota,Gamma0,GammaGF0,Lambda0, nu))
    end

    function nlm_expm(nlm0, s, A) result(nlm)

        ! Normalized solution of the linear problem, nlm(s) = u/(sqrt(4*Pi)*u_1) where u(s) = exp(s*A).nlm0
        ! This solves the full fabric model since the nonlinear DDRX sink is parallel to the state (it only renormalizes u)
        ! Uses exp(s*A).nlm0 = sum_n c_n*exp(lam_n*s)*v_n, where V.c = nlm0, so one eigendecomposition serves all states and targets

        implicit none

        complex(kind=dp), intent(in) :: nlm0(:,:), A(:,:) ! (state, nlm), (nlm, nlm)
        real(kind=dp), intent(in)    :: s(:) ! time if A is per unit time, effective strain if A is per unit effective strain
        complex(kind=dp)             :: nlm(size(nlm0,1),size(s),size(nlm0,2)) ! (state, target, nlm)
        complex(kind=dp)             :: lam(size(A,1)), V(size(A,1),size(A,1))
        complex(kind=dp)             :: c(size(A,1),size(nlm0,1)), u(size(A,1),size(nlm0,1)) ! (mode, state), (nlm, state)
        integer                      :: k1

        call eigmodes(A, lam,V,k1)
        c = modalamp(V, transpose(nlm0))
        do jj = 1,size(s) ! target
            u = matmul(V, spread(exp((lam-lam(k1))*s(jj)), 2, size(c,2))*c) ! the factor exp(lam(k1)*s) is left out since it cancels upon normalization (avoids overflow)
            do kk = 1,size(c,2) ! state
                nlm(kk,jj,:) = snorm*u(:,kk)/u(1,kk)
            end do
        end do
    end

    subroutine eigmodes(M, lam,V,k1) ! nopy

        ! Eigenvalues lam and right eigenvectors V(:,k) of a linear fabric operator M acting on nlm or rnlm (first component is n_0^0)
        ! k1 is the index of the infinite-strain solution: the leading mode among those with an isotropic (l=0) component, which excludes spurious modes of the truncated operator

        implicit none

        complex(kind=dp), intent(in)  :: M(:,:)
        complex(kind=dp), intent(out) :: lam(size(M,1)), V(size(M,1),size(M,1))
        integer, intent(out)          :: k1
        complex(kind=dp)              :: Mc(size(M,1),size(M,1)), cvl(1,1), cwork(4*size(M,1))
        real(kind=dp)                 :: Mr(size(M,1),size(M,1)), vl(1,1), work(4*size(M,1)), VR(size(M,1),size(M,1)), wr(size(M,1)), wi(size(M,1))
        integer                       :: n, inf

        n = size(M,1)
        if (all(aimag(M) == 0.0d0)) then
            ! Real operator (faster), e.g. flow that is mirror symmetric about the xz plane
            Mr = real(M)
            call dgeev('N','V', n, Mr, n, wr, wi, vl, 1, VR, n, work, size(work), inf)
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
            Mc = M ! overwritten by zgeev()
            call zgeev('N','V', n, Mc, n, lam, cvl, 1, V, n, cwork, size(cwork), work, inf)
        end if
        if (inf /= 0) stop 'specfab error: eigmodes(): eigendecomposition failed'

        k1 = maxloc(real(lam), 1, mask=abs(V(1,:)) > 1.0d-8)
    end

    function modalamp(V, x0) result(c) ! nopy

        ! Modal amplitudes c of the states x0, i.e. V.c = x0, given the eigenvectors V from eigmodes()

        implicit none

        complex(kind=dp), intent(in) :: V(:,:), x0(:,:) ! (component, mode), (component, state)
        complex(kind=dp)             :: c(size(x0,1),size(x0,2)) ! (mode, state)
        complex(kind=dp)             :: Vc(size(V,1),size(V,1))
        integer                      :: ipiv(size(V,1)), inf

        Vc = V ! overwritten by zgesv()
        c = x0
        call zgesv(size(V,1), size(x0,2), Vc, size(V,1), ipiv, c, size(V,1), inf)
        if (inf /= 0) stop 'specfab error: modalamp(): zgesv() failed'
    end

    !---------------------------------
    ! EULER INTEGRATORS
    !---------------------------------
    
    function nlm_LROT(nlm0, dt, Nt, D,W, iota) result(nlm)
        ! Euler integrator of lattice rotation
        implicit none
        complex(kind=dp), intent(in) :: nlm0(:)
        integer, intent(in)          :: Nt
        real(kind=dp), intent(in)    :: dt, D(:,:,:), W(:,:,:), iota
        complex(kind=dp)             :: nlm(Nt,size(nlm0))
        nlm(1,:) = nlm0 ! initial state
        do jj = 1,Nt-1 ! time step
            nlm(jj+1,:) = nlm(jj,:) + dt*matmul(M_LROT(0*nlm0, D(jj,:,:), W(jj,:,:), iota), nlm(jj,:)) ! Euler step
        end do
    end
    
    function ri_LROT(ri0, dt, Nt, D,W, iota) result(ri)
        ! Euler integrator of discrete version of lattice rotation
        implicit none
        real(kind=dp), intent(in) :: ri0(:,:) ! nn (crystallographic axis of nn'th grain), xyz
        integer, intent(in)       :: Nt
        real(kind=dp), intent(in) :: dt, D(:,:,:), W(:,:,:), iota
        real(kind=dp)             :: ri(Nt,size(ri0,1),size(ri0,2)), ri_new(size(ri0,1),size(ri0,2))
        ri(1,:,:) = ri0 ! initial state
        do ii = 1,Nt-1 ! time step
            ri_new = ri(ii,:,:) + dt*dri_LROT(ri(ii,:,:), D(ii,:,:), W(ii,:,:), iota) ! Euler step
            ri(ii+1,:,:) = ri_new/spread(norm2(ri_new,2), 2, 3) ! renormalize
        end do
    end

    !---------------------------------
    ! DISCRETE
    !---------------------------------
    
    function dri_LROT(ri, D,W, iota) result(dri)
        ! Discrete version of lattice rotation
        implicit none
        real(kind=dp), intent(in) :: ri(:,:) ! axis no, xyz
        real(kind=dp), intent(in) :: D(3,3), W(3,3), iota
        real(kind=dp)             :: mm(3,3), Wp(3,3), dri(size(ri,1),size(ri,2))
        do jj = 1,size(ri,1) ! grain no
            mm = outer(ri(jj,:), ri(jj,:))
            Wp = iota*(matmul(mm,D) - matmul(D,mm))
            dri(jj,:) = matmul(W+Wp, ri(jj,:))
        end do
    end

end module dynamics
