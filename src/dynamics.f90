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
    
    function M_DDRX_GF(nlm, tau) result(M)

        ! Gradient flow version of discontinuous DRX operator (EXPERIMENTAL)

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
    
    !!! DISCRETE !!!
    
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
    
    !!! EULER INTEGRATORS !!!
    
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

end module dynamics
