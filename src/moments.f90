! N. M. Rathmann <rathmann@nbi.ku.dk> and D. A. Lilien, 2019-

! Vector moments of CPO (aka. structure/orientation tensors)

module moments 

    use constants
    use irrep
    use tensorprod

    implicit none 
    
    integer, private :: ii,jj, kk,ll, mm,nn, oo,pp
    
    !-------------------
    ! ISOTROPIC TENSORS
    !-------------------
    
    real(kind=dp), parameter :: a2_iso(3,3)     = identity/3
    real(kind=dp), parameter :: a4_iso(3,3,3,3) = reshape([ ( ( ( ( (identity(ii,jj)*identity(kk,ll)+identity(ii,kk)*identity(jj,ll)+identity(ii,ll)*identity(jj,kk))/15, ii=1,3), jj=1,3), kk=1,3), ll=1,3) ], [3,3,3,3]) 
    
    ! Isotropic joint moment <q_j^2 q_k^2> of two orthogonal unit vectors (e.g. slip-system axes), averaged over all orientations of the triad
    real(kind=dp), parameter :: a4_joint_iso(3,3,3,3) = reshape([ ( ( ( ( (4*identity(ii,jj)*identity(kk,ll)-identity(ii,kk)*identity(jj,ll)-identity(ii,ll)*identity(jj,kk))/30, ii=1,3), jj=1,3), kk=1,3), ll=1,3) ], [3,3,3,3])
    
    real(kind=dp), parameter :: a6_iso(3,3,3,3,3,3) = reshape([( ( ( ( ( ( ( &
        identity(ii,jj)*a4_iso(kk,ll,mm,nn) + identity(ii,kk)*a4_iso(jj,ll,mm,nn) + identity(ii,ll)*a4_iso(jj,kk,mm,nn) &
      + identity(ii,mm)*a4_iso(jj,kk,ll,nn) + identity(ii,nn)*a4_iso(jj,kk,ll,mm) &
        )/7, ii=1,3), jj=1,3), kk=1,3), ll=1,3), mm=1,3), nn=1,3)], [3,3,3,3,3,3])

    integer, private, parameter :: ide(3,3)  = nint(identity)            ! integer identity, for counting index occurrences
    integer, private, parameter :: dfac(0:8) = (/1,0,1,0,3,0,15,0,105/)  ! (n-1)!! for even n, 0 for odd n
    real(kind=dp), parameter :: a8_iso(3,3,3,3,3,3,3,3) = reshape([( ( ( ( ( ( ( ( &
          dfac(ide(1,ii)+ide(1,jj)+ide(1,kk)+ide(1,ll)+ide(1,mm)+ide(1,nn)+ide(1,oo)+ide(1,pp)) &
        * dfac(ide(2,ii)+ide(2,jj)+ide(2,kk)+ide(2,ll)+ide(2,mm)+ide(2,nn)+ide(2,oo)+ide(2,pp)) &
        * dfac(ide(3,ii)+ide(3,jj)+ide(3,kk)+ide(3,ll)+ide(3,mm)+ide(3,nn)+ide(3,oo)+ide(3,pp)) &
        /945.0d0, ii=1,3), jj=1,3), kk=1,3), ll=1,3), mm=1,3), nn=1,3), oo=1,3), pp=1,3)], [3,3,3,3,3,3,3,3])
    
contains      

    !---------------------------------
    ! ORIENTATION TENSORS
    !---------------------------------

    function a2(nlm) 
        implicit none
        complex(kind=dp), intent(in) :: nlm(:)
        real(kind=dp)                :: a2(3,3)
        a2 = sph_to_a2(ev_c2sph(nlm))
    end

    function a4(nlm) 
        implicit none
        complex(kind=dp), intent(in) :: nlm(:)
        real(kind=dp)                :: a4(3,3, 3,3)
        a4 = sph_to_a4(ev_c4sph(nlm))
    end

    function a6(nlm) 
        implicit none
        complex(kind=dp), intent(in) :: nlm(:)
        real(kind=dp)                :: a6(3,3, 3,3, 3,3)
        a6 = sph_to_a6(ev_c6sph(nlm))
    end

    function a8(nlm) 
        implicit none
        complex(kind=dp), intent(in) :: nlm(:)
        real(kind=dp)                :: a8(3,3, 3,3, 3,3, 3,3)
        a8 = sph_to_a8(ev_c8sph(nlm))
    end
    
    !---------------------------------
    ! BUILD *MOMENTS* STATE
    !---------------------------------
    
    ! caxes_to_ak(caxes, weights) returns the k-th order structure tensor <c^k> = sum_n weights(n)*c_n^k/sum_n weights(n) of an ensemble of grains
    ! with c-axes caxes (need not be unit vectors) and weights (e.g. grain sizes; need not be normalized)
 
    function caxes_to_a2(caxes, weights) result(ak)
        implicit none
        real(kind=dp), intent(in) :: caxes(:,:), weights(:) ! (grain no, xyz), (grain no)
        real(kind=dp)             :: ak(3,3)
        ak = reshape(symfill(caxes_moments(caxes, weights, 2), 2, 3**2), [3,3])
    end
 
    function caxes_to_a4(caxes, weights) result(ak)
        implicit none
        real(kind=dp), intent(in) :: caxes(:,:), weights(:) ! (grain no, xyz), (grain no)
        real(kind=dp)             :: ak(3,3,3,3)
        ak = reshape(symfill(caxes_moments(caxes, weights, 4), 4, 3**4), [3,3,3,3])
    end
 
    function caxes_to_a6(caxes, weights) result(ak)
        implicit none
        real(kind=dp), intent(in) :: caxes(:,:), weights(:) ! (grain no, xyz), (grain no)
        real(kind=dp)             :: ak(3,3,3,3,3,3)
        ak = reshape(symfill(caxes_moments(caxes, weights, 6), 6, 3**6), [3,3,3,3,3,3])
    end
 
    function caxes_to_a8(caxes, weights) result(ak)
         implicit none
        real(kind=dp), intent(in) :: caxes(:,:), weights(:) ! (grain no, xyz), (grain no)
        real(kind=dp)             :: ak(3,3,3,3,3,3,3,3)
        ak = reshape(symfill(caxes_moments(caxes, weights, 8), 8, 3**8), [3,3,3,3,3,3,3,3])
    end
 
    function caxes_moments(caxes, weights, k) result(u) ! nopy
 
        ! Distinct entries u(nx,ny) = <cx^nx cy^ny cz^(k-nx-ny)> of <c^k> for an ensemble of grains (as used by symfill())
 
        implicit none
        real(kind=dp), intent(in) :: caxes(:,:), weights(:) ! (grain no, xyz), (grain no)
        integer, intent(in)       :: k
        real(kind=dp)             :: u(0:k,0:k), c(3)
        integer                   :: nx, ny
 
        u = 0.0d0
        do nn = 1, size(caxes,1)
            c = caxes(nn,:)/norm2(caxes(nn,:))
            do nx = 0, k
                do ny = 0, k-nx
                    u(nx,ny) = u(nx,ny) + weights(nn) * c(x)**nx * c(y)**ny * c(z)**(k-nx-ny)
                end do
            end do
        end do
        u = u/sum(weights)
    end

    !---------------------------------
    ! DEVIATORS OF MOMENTS
    !---------------------------------

    function dev_a2(a2)
    
        implicit none
        real(kind=dp), intent(in) :: a2(3,3)
        real(kind=dp)             :: dev_a2(3,3)
        
        dev_a2 = a2 - a2_iso ! a2 - I/3
    end
    
    function dev_a4(a4)
    
        ! Deviatoric part of a4 (Zheng and Zou, 2001)
       
        implicit none
        real(kind=dp), intent(in) :: a4(3,3,3,3)
        real(kind=dp)             :: dev_a4(3,3,3,3), a2I(3,3,3,3), a2(3,3)
        integer, parameter        :: n = 3
        
        a2 = reshape(matmul(reshape(a4, [n*n, n*n]), reshape(identity, [n*n])), [n, n]) ! a4 : I = a2
        
        a2I = reshape([ ( ( ( ( identity(ii,jj)*a2(kk,ll) + identity(ii,kk)*a2(jj,ll) + identity(ii,ll)*a2(jj,kk) &
                              + identity(jj,kk)*a2(ii,ll) + identity(jj,ll)*a2(ii,kk) + identity(kk,ll)*a2(ii,jj) , ii=1,3), jj=1,3), kk=1,3), ll=1,3) ], [3,3,3,3]) 
                              
        dev_a4 = a4 - 1.0d0/7*a2I + 15.0d0/35*a4_iso 
    end
    
    !---------------------------------
    ! SYMMETRIZATIONS
    !---------------------------------

    function a4_sym2(a4) result(X) ! nopy
        ! symmetric part of a4: (a4_jjkk + a_kkjj)/2
        implicit none
        real(kind=dp), intent(in) :: a4(3,3,3,3)
        real(kind=dp) :: X(3,3,3,3)
        integer :: jj,kk ! loop indices
        do jj=1,3
            do kk=1,3
                X(jj,kk,:,:) = (a4(jj,kk,:,:) + a4(:,:,jj,kk))/2
            end do
        end do
    end

    function a4_sym4(a4) result(X) ! nopy
        ! symmetric part of a4: (a4_jkjk + a4_kjkj + a4_jkkj + a4_kjjk)/4
        ! input a4(j,j,k,k) = <m'_j m'_j m'_k m'_k>
        implicit none
        real(kind=dp), intent(in) :: a4(3,3,3,3)
        real(kind=dp) :: X(3,3,3,3)
        integer :: ii,jj,kk,ll ! loop indices
        do ii=1,3
            do jj=1,3
                do kk=1,3
                    do ll=1,3
                        X(ii,jj,kk,ll) = (a4(ii,kk,jj,ll) + a4(kk,jj,ii,ll) + a4(ii,ll,kk,jj) + a4(ll,jj,kk,ii))/4 
                    end do
                end do
            end do
        end do
    end

    !---------------------------------
    ! MANDEL FORMS
    !---------------------------------
    
    function a2_Mandel(nlm) result(ev)
        ! 6x1 Mandel vector of a2
        implicit none
        complex(kind=dp), intent(in) :: nlm(:)
        real(kind=dp)                :: ev(6)
        
        ev = mat_to_mvec(a2(nlm)) 
    end

    function a4_Mandel(nlm) result(ev)
        ! 6x6 Mandel matrix of a4
        implicit none
        complex(kind=dp), intent(in) :: nlm(:)
        complex(kind=dp)             :: n00, n2m(-2:2), n4m(-4:4), n6m(-6:6)
        real(kind=dp)                :: k, ev(6,6)
        
        k = 0.0d0
        ev = 0.0d0
        call decompose_nlm(nlm, n00,n2m,n4m,n6m)
        include "include/a4_Mandel__body.inc"
        ev = ev * k/ev_c0(n00)
    end

    function ev_c0(n00) result(ev) ! nopy
        ! Integral over orientation distribution
        complex(kind=dp), intent(in) :: n00
        real(kind=dp) :: ev
        ev = real(sqrt(4*Pi)*n00)
    end
    
    !---------------------------------
    ! AUX
    !---------------------------------
    
    subroutine decompose_nlm(nlm, n00,n2m,n4m,n6m) ! nopy

        implicit none
        
        complex(kind=dp), intent(in)  :: nlm(:)
        complex(kind=dp), intent(out) :: n00, n2m(-2:2), n4m(-4:4), n6m(-6:6)

        n4m = 0.0d0
        n6m = 0.0d0
        
        n00 = nlm(L0rng)
        n2m = nlm(L2rng)
        if (size(nlm) >= L4len) n4m = nlm(L4rng)
        if (size(nlm) >= L6len) n6m = nlm(L6rng)
    end
    
    !---------------------------------
    ! ORTHOGONAL MOMENTS
    !---------------------------------

    ! Routines for olivine paper that approximate dynamics on SO(3) in terms of S^2 X S^2
    
    function a2_orth(blm,nlm) result(ev)
    
        ! Calculates <v^2> where v = b x n
        ! Identically includes xi=sin^2(alpha) kernel due to cross product

        implicit none
        complex(kind=dp), intent(in) :: blm(:), nlm(:)
        real(kind=dp)                :: k=0.0, norm=0.0, ev(3,3)
        complex(kind=dp)             :: b00,n00, b2m(-2:2),n2m(-2:2), b4m(-4:4),n4m(-4:4), b6m(-6:6),n6m(-6:6)
        
        call decompose_nlm(blm, b00,b2m,b4m,b6m)
        call decompose_nlm(nlm, n00,n2m,n4m,n6m)
        
        ev = 0.0
        include "include/ev_v2__body.inc"
        ev = ev * k/norm
    end
    
    function a4_orth(blm,nlm) result(ev)
    
        ! Calculates <v^4> where v = b x n
        ! Identically includes xi=sin^4(alpha) kernel due to cross product

        implicit none
        complex(kind=dp), intent(in) :: blm(:), nlm(:)
        real(kind=dp)                :: k=0.0, norm=0.0, ev(3,3,3,3)
        complex(kind=dp)             :: b00,n00, b2m(-2:2),n2m(-2:2), b4m(-4:4),n4m(-4:4), b6m(-6:6),n6m(-6:6)

        call decompose_nlm(blm, b00,b2m,b4m,b6m)
        call decompose_nlm(nlm, n00,n2m,n4m,n6m)
        
        ev = 0.0
        include "include/ev_v4__body.inc"
        ev = ev * k/norm 
    end
  
    function a4_joint(blm,nlm) result(ev)
    
        ! Calculates < b^2 n^2 xi(r,r') > where kernel xi=sin^2(alpha) where alpha = angle between n and b vectors

        implicit none
        complex(kind=dp), intent(in) :: blm(:), nlm(:)
        real(kind=dp)                :: k=0.0, norm=0.0, ev(3,3,3,3)
        complex(kind=dp)             :: b00,n00, b2m(-2:2),n2m(-2:2), b4m(-4:4),n4m(-4:4), b6m(-6:6),n6m(-6:6)

        call decompose_nlm(blm, b00,b2m,b4m,b6m)
        call decompose_nlm(nlm, n00,n2m,n4m,n6m)
        
        ev = 0.0
        include "include/ev_c2b2__body.inc"
        ev = ev * k/norm 
    end
    
    function a4_jointcross(blm,nlm) result(ev)
    
        ! Calculates <n^2 v^2> where v = b x n 
        ! Identically includes xi=sin^2(alpha) kernel due to cross product

        implicit none
        complex(kind=dp), intent(in) :: blm(:), nlm(:)
        real(kind=dp)                :: k=0.0, norm=0.0, ev(3,3,3,3)
        complex(kind=dp)             :: b00,n00, b2m(-2:2),n2m(-2:2), b4m(-4:4),n4m(-4:4), b6m(-6:6),n6m(-6:6)

        call decompose_nlm(blm, b00,b2m,b4m,b6m)
        call decompose_nlm(nlm, n00,n2m,n4m,n6m)
        
        ev = 0.0
        include "include/ev_c2v2__body.inc"
        ev = ev * k/norm 
    end

    subroutine ai_ortho(qlm_1,qlm_2,qlm_3, a2_i, a4_ii, a4_jk)
    
        implicit none
        
        complex(kind=dp), intent(in) :: qlm_1(:), qlm_2(:), qlm_3(:) ! distributions of of slip-system axes qi = (b,n,v), respectively
        real(kind=dp), intent(out)   :: a2_i(3, 3,3), a4_ii(3, 3,3,3,3), a4_jk(3, 3,3,3,3) ! a4_jk = <m_j m_j m_k m_k>

        a2_i(1, :,:)      = a2(qlm_1) ! <q1^2>
        a2_i(2, :,:)      = a2(qlm_2) ! <q2^2>
        a4_ii(1, :,:,:,:) = a4(qlm_1) ! <q1^4>
        a4_ii(2, :,:,:,:) = a4(qlm_2) ! <q2^4>
        a4_jk(3, :,:,:,:) = a4_joint(qlm_1,qlm_2) ! <q1^2 q2^2>

        ! Is qlm_3 given? Use it
        if (real(qlm_3(1)) > 1e-8) then
            a2_i(3, :,:)      = a2(qlm_3) ! <q3^2>
            a4_ii(3, :,:,:,:) = a4(qlm_3) ! <q3^4>
            a4_jk(1, :,:,:,:) = a4_joint(qlm_2,qlm_3) ! <q2^2 q3^2>
            a4_jk(2, :,:,:,:) = a4_joint(qlm_1,qlm_3) ! <q1^2 q3^2>
            
        ! else derive qlm_3 from qlm_1, qlm_2 (i.e. v from n,b distributions)
        else
            a2_i(3, :,:)      = a2_orth(qlm_1, qlm_2) ! <q3^2> 
            a4_ii(3, :,:,:,:) = a4_orth(qlm_1, qlm_2) ! <q3^4>
            a4_jk(1, :,:,:,:) = a4_jointcross(qlm_2,qlm_1) ! <q2^2 q3^2> 
            a4_jk(2, :,:,:,:) = a4_jointcross(qlm_1,qlm_2) ! <q1^2 q3^2> 
        end if
    end
    
    subroutine ai_ortho_discrete(qi, a2_i, a4_ii, a4_jk)

        implicit none
        
        real(kind=dp), intent(in)  :: qi(:,:,:) ! (3,3,N) = (m'_i, xyz comp., grain no.) 
        real(kind=dp), intent(out) :: a2_i(3, 3,3), a4_ii(3, 3,3,3,3), a4_jk(3, 3,3,3,3)
        real(kind=dp) :: q1(3), q2(3), q3(3)
        integer       :: ii, nn, N

        a2_i  = 0.0d0
        a4_ii = 0.0d0
        a4_jk = 0.0d0
        
        N = size(qi, dim=3) ! number of grains
        
        do nn=1,N
        
            do ii=1,3
                q1 = qi(ii,:,nn) ! use q1 as dummy
                a2_i(ii, :,:)      = a2_i(ii, :,:)      + outer(q1,q1)/N
                a4_ii(ii, :,:,:,:) = a4_ii(ii, :,:,:,:) + outer4(q1,q1,q1,q1)/N
            end do 
            
            q1 = qi(1,:,nn)
            q2 = qi(2,:,nn)
            q3 = qi(3,:,nn)
            
            a4_jk(1, :,:,:,:) = a4_jk(1, :,:,:,:) + outer4(q2,q2, q3,q3)/N
            a4_jk(2, :,:,:,:) = a4_jk(2, :,:,:,:) + outer4(q1,q1, q3,q3)/N
            a4_jk(3, :,:,:,:) = a4_jk(3, :,:,:,:) + outer4(q1,q1, q2,q2)/N
        end do
    end    
   
end module moments
