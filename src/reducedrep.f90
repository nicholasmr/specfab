! N. M. Rathmann <rathmann@nbi.ku.dk>, 2022-

! Reduced form (rnlm) of the state vector (nlm), noting that real-valued ODFs fulfill n_l^{-m} = (-1)^m conj(n_l^m):
!
!   nlm  = (n_0^0, n_2^-2, n_2^-1, n_2^0, n_2^1, n_2^2, n_4^-4, ..., n_4^0, ..., n_4^4, ...)
!   rnlm = (n_0^0,                 n_2^0, n_2^1, n_2^2,              n_4^0, ..., n_4^4, ...)

module reducedrep

    use constants
    use dynamics

    implicit none

    integer, private :: ll,mm ! loop indices

    integer, parameter :: rnlm_lenvec(0:Lcapmax) = [((ll+2)**2/4, ll=0, Lcapmax, 1)] ! rnlm length for a given L: sum_{l=0}^L (l+1) **for even l** = (L+2)^2/4
    integer, parameter :: rnlm_lenmax = int( (Lcapmax+2)*(Lcapmax+2)/4 ) ! = rnlm_lenvec(Lcapmax), explicitly written for f2py support
    integer, parameter :: rlm(2,rnlm_lenmax) = reshape([((ll,mm, mm=0,ll), ll=0,Lcapmax,2)], [2,rnlm_lenmax]) ! (l,m) values of the coefficients in rnlm

    ! For each rnlm entry n_l^m: index of n_l^{+m} (Ip) and n_l^{-m} (In) in nlm, and the factor (-1)^m relating them (zero for m=0 so that the m=0 modes are not counted twice)
    integer, parameter, private :: Ip(rnlm_lenmax)  = [((IL0(ll)+mm, mm=0,ll), ll=0,Lcapmax,2)]
    integer, parameter, private :: In(rnlm_lenmax)  = [((IL0(ll)-mm, mm=0,ll), ll=0,Lcapmax,2)]
    integer, parameter, private :: sgn(rnlm_lenmax) = [(((-1)**mm*min(mm,1), mm=0,ll), ll=0,Lcapmax,2)]

contains

    !---------------------------------
    ! CONVERT BETWEEN FULL AND REDUCED FORMS
    !---------------------------------

    function nlm_to_rnlm(nlm, rnlm_len) result(rnlm)

        implicit none
        complex(kind=dp), intent(in) :: nlm(:)
        integer, intent(in)          :: rnlm_len
        complex(kind=dp)             :: rnlm(rnlm_len)

        rnlm = nlm(Ip(1:rnlm_len))
    end

    function rnlm_to_nlm(rnlm, nlm_len) result(nlm)

        implicit none
        complex(kind=dp), intent(in) :: rnlm(:)
        integer, intent(in)          :: nlm_len
        complex(kind=dp)             :: nlm(nlm_len)
        integer                      :: n

        n = size(rnlm)
        nlm(In(1:n)) = sgn(1:n)*conjg(rnlm) ! m<0 modes (also zeros the m=0 modes, which are set next)
        nlm(Ip(1:n)) = rnlm                 ! m>=0 modes
    end

    !---------------------------------
    ! REDUCED FABRIC DYNAMICS
    !---------------------------------

    function reduce_M(M, rnlm_len) result(Mk)

        ! Reduce the full matrix M, where d/dt nlm = matmul(M,nlm) for any process (M_LROT, M_DDRX, ...), to the real matrices Mrr, Mri, Mir, Mii such that
        !
        !   d/dt  real(rnlm) = matmul(Mrr,real(rnlm)) + matmul(Mri,aimag(rnlm))
        !   d/dt aimag(rnlm) = matmul(Mir,real(rnlm)) + matmul(Mii,aimag(rnlm))
        !
        ! Rows of M for m>=0 give d/dt rnlm = matmul(Mp,rnlm) + matmul(Mn,conjg(rnlm)), where Mp (Mn) couples to the +m (-m) modes of nlm.
        ! Hence d/dt rnlm = matmul(Mp+Mn,real(rnlm)) + i*matmul(Mp-Mn,aimag(rnlm)), which is split into real and imaginary parts below.
        ! In the xz frame rnlm is real, so Mrr suffices.

        implicit none
        complex(kind=dp), intent(in) :: M(:,:)
        integer, intent(in)          :: rnlm_len
        real(kind=dp)                :: Mk(4,rnlm_len,rnlm_len) ! k = rr, ri, ir, ii (the first dimension)
        complex(kind=dp)             :: Mp(rnlm_len,rnlm_len), Mn(rnlm_len,rnlm_len)

        Mp = M(Ip(1:rnlm_len),Ip(1:rnlm_len))
        Mn = M(Ip(1:rnlm_len),In(1:rnlm_len)) * spread(sgn(1:rnlm_len),1,rnlm_len) ! column-wise factor (-1)^m

        Mk(1,:,:) = +real( Mp+Mn) ! = Mrr
        Mk(2,:,:) = -aimag(Mp-Mn) ! = Mri
        Mk(3,:,:) = +aimag(Mp+Mn) ! = Mir
        Mk(4,:,:) = +real( Mp-Mn) ! = Mii
    end

    !---------------------------------
    ! HELPERS FOR BULDING NODAL MATRICES IN UFL
    !---------------------------------
    
    function rnlm_to_nlm_arr(rnlm, nlm_len) result(nlm)
        implicit none
        complex(kind=dp), intent(in) :: rnlm(:,:)
        integer, intent(in)          :: nlm_len
        complex(kind=dp)             :: nlm(size(rnlm,1),nlm_len)
        integer                      :: nn
        do nn=1,size(rnlm,1); nlm(nn,:) = rnlm_to_nlm(rnlm(nn,:), nlm_len); end do
    end
    
    function Mk_LROT_arr(eps, omg, iota, nlm_len, rnlm_len) result(Mk)
        implicit none
        real(kind=dp), intent(in) :: eps(:,:,:), omg(:,:,:), iota
        integer, intent(in)       :: nlm_len, rnlm_len
        real(kind=dp)             :: Mk(4,size(eps,1),rnlm_len,rnlm_len)
        complex(kind=dp)          :: nlm(nlm_len) ! dummy
        integer                   :: nn
        do nn=1,size(eps,1)
            Mk(:,nn,:,:) = reduce_M(M_LROT(nlm, eps(nn,:,:), omg(nn,:,:), iota), rnlm_len)
        end do        
    end

    function Mk_DDRX_src_arr(tau, nlm_len, rnlm_len) result(Mk)
        implicit none
        real(kind=dp), intent(in) :: tau(:,:,:)
        integer, intent(in)       :: nlm_len, rnlm_len
        real(kind=dp)             :: Mk(4,size(tau,1),rnlm_len,rnlm_len)
        complex(kind=dp)          :: nlm(nlm_len) ! dummy
        integer                   :: nn
        do nn=1,size(tau,1)
            Mk(:,nn,:,:) = reduce_M(M_DDRX_src(nlm, tau(nn,:,:)), rnlm_len)
        end do        
    end
    
    function Mk_DDRXGF_arr(tau, nlm_len, rnlm_len) result(Mk)
        implicit none
        real(kind=dp), intent(in) :: tau(:,:,:)
        integer, intent(in)       :: nlm_len, rnlm_len
        real(kind=dp)             :: Mk(4,size(tau,1),rnlm_len,rnlm_len)
        complex(kind=dp)          :: nlm(nlm_len) ! dummy
        integer                   :: nn
        do nn=1,size(tau,1)
            Mk(:,nn,:,:) = reduce_M(M_DDRXGF(nlm, tau(nn,:,:)), rnlm_len)
        end do        
    end
    
    function Mk_CDRX_arr(N, nlm_len, rnlm_len) result(Mk)
        implicit none
        integer, intent(in) :: N, nlm_len, rnlm_len
        real(kind=dp)       :: Mk(4,N,rnlm_len,rnlm_len)
        complex(kind=dp)    :: nlm(nlm_len) ! dummy
        integer             :: nn
        do nn=1,N
            Mk(:,nn,:,:) = reduce_M(cmplx(M_CDRX(nlm), 0d0, kind=dp), rnlm_len)
        end do        
    end
    
    function Mk_REG_arr(eps, nlm_len, rnlm_len) result(Mk)
        implicit none
        real(kind=dp), intent(in) :: eps(:,:,:)
        integer, intent(in)       :: nlm_len, rnlm_len
        real(kind=dp)             :: Mk(4,size(eps,1),rnlm_len,rnlm_len)
        complex(kind=dp)          :: nlm(nlm_len) ! dummy
        integer                   :: nn
        do nn=1,size(eps,1)
            Mk(:,nn,:,:) = reduce_M(cmplx(M_REG(nlm, eps(nn,:,:)), 0d0, kind=dp), rnlm_len)
        end do        
    end

    function Mk_REG0_arr(eps, nu, expo, nlm_len, rnlm_len) result(Mk)
        implicit none
        real(kind=dp), intent(in) :: eps(:,:,:), nu, expo
        integer, intent(in)       :: nlm_len, rnlm_len
        real(kind=dp)             :: Mk(4,size(eps,1),rnlm_len,rnlm_len)
        complex(kind=dp)          :: nlm(nlm_len) ! dummy
        integer                   :: nn
        do nn=1,size(eps,1)
            Mk(:,nn,:,:) = reduce_M(cmplx(M_REG0(nlm, eps(nn,:,:), nu, expo), 0d0, kind=dp), rnlm_len)
        end do        
    end

end module reducedrep
