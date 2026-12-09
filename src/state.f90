! N. M. Rathmann <rathmann@nbi.ku.dk>, 2023-

! CPO state routines (rotation, ideal states, frames, ...)

module state 

    use constants
    use moments

    implicit none 
    
    integer, private :: ii,kk,ll,mm,nn
    
    integer, parameter :: dummy_state = 0 ! avoid f2py skip
    
contains

    subroutine get_lm(L, lm_L, nlm_len)
    
        implicit none
        
        integer, intent(in)  :: L
        integer, intent(out) :: nlm_len
        integer, intent(out) :: lm_L(2, (L+1)*(L+2)/2 )
        
        nlm_len = nlm_lenvec(L)
        lm_L(:,:) = lm(:,:nlm_len)
    end 
    
    function nlmlen_to_L(nlmlen) result(L)

        implicit none

        integer, intent(in) :: nlmlen        
        integer             :: L
        
        L = nint( (-3 + sqrt(1d0 + 8*nlmlen))/2d0 )
    end
    
    !---------------------------------
    ! BUILD *SPECTRAL* STATE
    !---------------------------------

    function caxes_to_nlm(caxes, weights, L) result(nlm)

        ! CPO state nlm (truncated at L) of an ensemble of grains with c-axes caxes and weights (e.g. grain sizes; need not be normalized),
        ! given by n_l^m = sum_n weights(n)*conj(Y_l^m(c_n))/sum_n weights(n). Odd-l terms are omitted since the distribution is antipodally symmetric.

        implicit none
        real(kind=dp), intent(in) :: caxes(:,:), weights(:) ! (grain no, xyz), (grain no)
        integer, intent(in)       :: L
        complex(kind=dp)          :: nlm( (L+1)*(L+2)/2 ) ! cannot use nlm_lenvec(L) with f2py
        complex(kind=dp)          :: Ylm(0:L,0:L) ! (l,m) for m>=0
        integer                   :: lk, mk ! (l,m) of coefficient kk

        nlm = 0.0d0
        do nn = 1, size(caxes,1)
            Ylm = ylm_vec(caxes(nn,:)/norm2(caxes(nn,:)), L)
            do kk = 1, size(nlm)
                lk = lm(1,kk); mk = lm(2,kk)
                if (mk >= 0) nlm(kk) = nlm(kk) + weights(nn)*conjg(Ylm(lk,mk))
                if (mk <  0) nlm(kk) = nlm(kk) + weights(nn)*(-1)**abs(mk)*Ylm(lk,-mk) ! conj(Y_l^m) = (-1)^m Y_l^{-m}
            end do
        end do
        nlm = nlm/sum(weights)
    end

    function ylm_vec(c, L) result(Ylm) ! nopy

        ! Spherical harmonics Y_l^m(c) (Condon-Shortley phase) for l=0,...,L and m=0,...,l, for unit vector c.
        ! Uses the normalized recurrences Y_m^m ~ (x+i*y)*Y_{m-1}^{m-1}, Y_{m+1}^m ~ z*Y_m^m, and Y_l^m ~ z*Y_{l-1}^m - Y_{l-2}^m, which avoids angles and factorials.

        implicit none
        real(kind=dp), intent(in) :: c(3)
        integer, intent(in)       :: L
        complex(kind=dp)          :: Ylm(0:L,0:L) ! (l,m), zero for m>l

        Ylm = 0.0d0
        Ylm(0,0) = snorm
        do mm = 0, L
            if (mm > 0) Ylm(mm,mm) = -sqrt((2*mm+1)/(2.0d0*mm)) * cmplx(c(x),c(y),kind=dp)*Ylm(mm-1,mm-1)
            if (mm < L) Ylm(mm+1,mm) = sqrt(2*mm+3.0d0) * c(z)*Ylm(mm,mm)
            do ll = mm+2, L
                Ylm(ll,mm) = sqrt((4*ll**2-1.0d0)/(ll**2-mm**2)) * (c(z)*Ylm(ll-1,mm) - sqrt(((ll-1)**2-mm**2)/(4*(ll-1)**2-1.0d0))*Ylm(ll-2,mm))
            end do
        end do
    end
    
    function a2_to_nlm(a2) result(nlm)
        implicit none
        real(kind=dp), intent(in) :: a2(3,3)
        complex(kind=dp)          :: nlm(L2len) 
        nlm = (0.0d0, 0.0d0) ! init
        include "include/a2_to_nlm__body.inc"
    end

    function a4_to_nlm(a4) result(nlm)
        implicit none
        real(kind=dp), intent(in) :: a4(3,3,3,3)
        complex(kind=dp)          :: nlm(L4len) 
        real(kind=dp)             :: a4Mandel(6,6)        
        nlm = 0.0d0 ! init
        a4Mandel = a4_to_mmat(a4) ! 6x6 Mandel matrix of a4
        include "include/a4_to_nlm__body.inc"
    end

    function a6_to_nlm(a6) result(nlm)
        implicit none
        real(kind=dp), intent(in) :: a6(3,3,3,3,3,3)
        complex(kind=dp)          :: nlm(L6len) 
        nlm = 0.0d0 ! init
        include "include/a6_to_nlm__body.inc"
    end

    !---------------------------------
    ! ROTATION
    !---------------------------------

    function rotate_nlm(nlm, theta, phi) result(nlm_rot)

        ! Rotated CPO state nlm (any even truncation L <= Lcapmax), given by nlm_rot = D.nlm for each l, where D_{mn} = d^l_{mn}(theta)*exp(-i*n*phi) is the Wigner D matrix.
        ! E.g. rotate_nlm(rotate_nlm(nlm, theta,0.0d0), 0.0d0,phi) rotates a CPO symmetric about z to be symmetric about the direction with colatitude theta and longitude phi.
        ! The Wigner small-d matrices d^l_{mn}(theta) are calculated by a stable three-term recurrence in l, starting from their closed form for max(|m|,|n|) = l.

        implicit none
        complex(kind=dp), intent(in) :: nlm(:)
        real(kind=dp), intent(in)    :: theta, phi
        complex(kind=dp)             :: nlm_rot(size(nlm))
        integer, parameter           :: N = Lcapmax
        real(kind=dp), allocatable   :: d(:,:,:) ! d^l, d^(l-1), d^(l-2) stored cyclically in slot l mod 3
        real(kind=dp)                :: isl(-N:N), sl1(-N:N) ! 1/sqrt(l^2-m^2), sqrt((l-1)^2-m^2)
        real(kind=dp)                :: ct, chp(0:2*N), shp(0:2*N), b ! cos(theta), powers of cos(theta/2) and sin(theta/2), sqrt of binomial coefficient
        complex(kind=dp)             :: expphi(-N:N)
        integer                      :: L, i0, i1, i2 ! truncation, slots of d^l, d^(l-1), d^(l-2)

        ! Truncation L from the length of nlm
        L = 0
        do while (L < Lcapmax .and. nlm_lenvec(L) < size(nlm))
            L = L+2
        end do
        if (nlm_lenvec(L) /= size(nlm)) stop 'specfab error: rotate_nlm(): length of nlm does not correspond to an even truncation L <= Lcapmax'

        do nn = -L, L
            expphi(nn) = exp(-i*nn*phi)
        end do
        ct = cos(theta)
        chp(0) = 1.0d0; shp(0) = 1.0d0
        do kk = 1, 2*L
            chp(kk) = chp(kk-1)*cos(theta/2)
            shp(kk) = shp(kk-1)*sin(theta/2)
        end do

        nlm_rot = 0.0d0
        allocate(d(-L:L,-L:L,0:2))
        d = 0.0d0
        do ll = 0, L
            i0 = mod(ll,3); i1 = mod(ll+2,3); i2 = mod(ll+1,3)

            ! Interior, max(|m|,|n|) < l, by recurrence
            if (ll == 1) d(0,0,i0) = ct
            if (ll >= 2) then
                do mm = -ll+1, ll-1
                    isl(mm) = 1/sqrt(real(ll**2-mm**2,kind=dp))
                    sl1(mm) = sqrt(real((ll-1)**2-mm**2,kind=dp))
                end do
                do nn = -ll+1, ll-1
                    do mm = -ll+1, ll-1
                        d(mm,nn,i0) = ( ll*(2*ll-1)*(ct - mm*nn/real((ll-1)*ll,kind=dp))*d(mm,nn,i1) - ll*sl1(mm)*sl1(nn)/(ll-1)*d(mm,nn,i2) )*isl(mm)*isl(nn)
                    end do
                end do
            end if

            ! Edges, max(|m|,|n|) = l, in closed form: d^l_{l,n} = (-1)^(l-n)*b*cos(theta/2)^(l+n)*sin(theta/2)^(l-n) and d^l_{-l,n} = b*cos(theta/2)^(l-n)*sin(theta/2)^(l+n),
            ! where b = sqrt((2l)!/((l+n)!(l-n)!)), and d^l_{n,m} = (-1)^(n-m)*d^l_{m,n} (convention where d^1_{1,0} = -sin(theta)/sqrt(2))
            b = 1.0d0
            do nn = -ll, ll
                if (nn > -ll) b = b*sqrt(real(ll-nn+1,kind=dp)/(ll+nn))
                d( ll,nn,i0) = (-1)**(ll-nn)*b*chp(ll+nn)*shp(ll-nn)
                d(-ll,nn,i0) = b*chp(ll-nn)*shp(ll+nn)
                d(nn, ll,i0) = (-1)**abs(ll-nn)*d( ll,nn,i0)
                d(nn,-ll,i0) = (-1)**abs(ll+nn)*d(-ll,nn,i0)
            end do

            if (mod(ll,2) == 0) nlm_rot(IL(ll):IL(ll)+2*ll) = matmul(d(-ll:ll,-ll:ll,i0), expphi(-ll:ll)*nlm(IL(ll):IL(ll)+2*ll))
        end do
    end
    
    function rotate_nlm_xz2xy(nlm) result (nlm_rot)

        implicit none

        complex(kind=dp), intent(in) :: nlm(:) ! nlm truncated at L=12
        complex(kind=dp)             :: nlm_rot(size(nlm))
        real(kind=dp), parameter     :: deg90 = Pi/2
        
        nlm_rot = rotate_nlm(nlm,     0.0d0, -deg90) ! 90 deg clockwise around z 
        nlm_rot = rotate_nlm(nlm_rot, +deg90, 0.0d0) ! 90 deg counterclockwise around y 
        nlm_rot = rotate_nlm(nlm_rot, 0.0d0, +deg90) ! 90 deg counterclockwise around z 
    end
    
    function rotate_vector(v, theta, phi) result(w)
    
        ! theta is angle rotating z->x, i.e. around y
        ! phi   is angle rotating x->y, i.e. around z
        
        implicit none
        
        real(kind=dp), intent(in) :: v(3), theta, phi
        real(kind=dp) :: w(3), Rz(3,3), Ry(3,3)
        
        Rz = reshape([+cos(phi),+sin(phi),0.0d0, & ! column major, so this row is Rz(:,1)
                      -sin(phi),+cos(phi),0.0d0, &
                          0.0d0,0.0d0,1.0d0],[3,3])
                          
        Ry = reshape([ +cos(theta),0.0d0,-sin(theta), & ! column major, so this row is Ry(:,1)
                             0.0d0,1.0d0,0.0d0, &
                       +sin(theta),0.0d0,+cos(theta)],[3,3])
                       
        w = matmul(Ry,matmul(Rz,v))
    end

    
    !---------------------------------
    ! IDEAL STATES
    !---------------------------------

    function nlm_iso(L)

        ! Isotropic and normalized state for truncation L

        implicit none
        
        integer, intent(in) :: L
        complex(kind=dp)    :: nlm_iso( (L+1)*(L+2)/2 )
        
        nlm_iso = 0.0d0
        nlm_iso(1) = snorm
    end

    function nlm_idealz(colat, L) 
    
        ! delta function (if colat=0) or ring delta function (if colat>0) aligned with the vertical direction z (and antipodally symmetric)
        ! The ring is the longitude average of a delta function at colatitude colat, so only its zonal coefficients n_l^0 = Y_l^0(colat) are kept

        implicit none

        real(kind=dp), intent(in) :: colat ! colat of delta
        integer, intent(in)       :: L
        complex(kind=dp)          :: nlm_idealz( (L+1)*(L+2)/2 ) ! cannot use nlm_lenvec(L) with f2py
        complex(kind=dp)          :: Ylm(0:L,0:L)

        Ylm = ylm_vec([sin(colat), 0.0d0, cos(colat)], L)
        nlm_idealz = 0.0d0
        do ll = 0, L, 2
            nlm_idealz(IL0(ll)) = Ylm(ll,0) ! n_l^0 = Y_l^0(colat)
        end do
    end

    function nlm_ideal(m, colat, L) result(nlm_rot)
    
        implicit none
        
        real(kind=dp), intent(in) :: m(3), colat ! symmetry axis, circle colat w.r.t. m
        integer, intent(in)       :: L
        complex(kind=dp)          ::     nlm( (L+1)*(L+2)/2 ) ! cannot use nlm_lenvec(L) with f2py
        complex(kind=dp)          :: nlm_rot( (L+1)*(L+2)/2 ) ! cannot use nlm_lenvec(L) with f2py
        real(kind=dp)             :: theta, phi
        
        nlm(:) = nlm_idealz(colat, L)
        theta = acos(m(3))
        phi = atan2(m(2),m(1))
        nlm_rot = rotate_nlm(rotate_nlm(nlm, theta,0d0), 0d0,phi)
    end
    
    function nhat40_empcorr_ice(nhat20) result(nhat40)
    
        ! Emperical correlation between nhat40=n40/n00 and nhat20=n20/n00 in a vertically symmetric frame, based on ice cores.
    
        implicit none
        
        real(kind=dp), intent(in) :: nhat20(:)
        real(kind=dp)             :: nhat40(size(nhat20))
        real(kind=dp), parameter  :: a=0.07283201d0, b=0.47585027d0, c=-0.27165286d0, d=0.14299372d0
        real(kind=dp), parameter  :: eps = 1.0d-4, lolim = -sqrt(5.0d0)/2, uplim = +sqrt(5.0d0)
        
        if (any(nhat20 > uplim+eps)) stop 'nhat40_empcorr_ice() error: nhat20 > sqrt(5)'
        if (any(nhat20 < lolim-eps)) stop 'nhat40_empcorr_ice() error: nhat20 < -sqrt(5)/2'

        do ii = 1, size(nhat20)
            if (nhat20(ii) > (uplim-eps)) then
                nhat40(ii) = 3.0d0 ! delta value
            else if (nhat20(ii) < (lolim+eps)) then
                nhat40(ii) = 1.1249998952803144d0 ! delta girdle value
            else
                nhat40(ii) = a*nhat20(ii) + b*nhat20(ii)**2 + c*nhat20(ii)**3 + d*nhat20(ii)**4
            end if
        end do

    end
    
    !---------------------------------
    ! METRICS
    !---------------------------------
    
    function Sl(nlm, l)
    
        ! Angular power spectrum S(l) at degree l
        
        implicit none

        complex(kind=dp), intent(in) :: nlm(:)
        integer, intent(in)          :: l
        real(kind=dp)                :: Sl
        complex(kind=dp)             :: nlm_sub(2*l+1)
        
        nlm_sub(:) = nlm(IL(l):(IL(l+2)-1)) ! [n_l^-l, ... n_l^l]
        Sl = 1.0d0/(2*l+1) * sum(abs(nlm_sub)**2) 
    end
    
    subroutine powerspectrum(nlm,Lmax, S,l)
    
        ! Normalized angular power spectrum S(l)/S(0) for all l <= Lmax
        
        implicit none

        complex(kind=dp), intent(in) :: nlm(:)
        integer, intent(in)          :: Lmax
        real(kind=dp), intent(out)   :: S( Lmax/2+1 ) ! S(l)
        integer, intent(out)         :: l( Lmax/2+1 ) ! list of l values (e.g. 0,2,4 for L=4)
        
        l(:) = [(ll, ll=0, Lmax, 2)] ! (0, 2, 4, ..., L)
        S(:) = [(Sl(nlm,l(ii)), ii=1, size(l))]
        S(:) = S(:)/S(1) ! normalize
    end

    function pfJ(nlm, Lmax) result(J)
    
        ! Pole figure J index, optionally truncated at Lmax
        
        implicit none

        complex(kind=dp), intent(in)  :: nlm(:)
        real(kind=dp)                 :: J
        integer, intent(in), optional :: Lmax
        integer                       :: nlm_len

        nlm_len = size(nlm)
        if (present(Lmax) .and. Lmax .ge. 2) nlm_len = nlm_lenvec(Lmax)
        J = 4*Pi * sum(abs(nlm(:nlm_len))**2)
    end
    
    function pfJ_arr(nlm, Lmax) result(J)
    
        implicit none

        complex(kind=dp), intent(in)  :: nlm(:,:)
        real(kind=dp)                 :: J(size(nlm,1)) 
        integer, intent(in), optional :: Lmax

        J = 0.0d0 ! init
        do nn = 1,size(nlm,1)
            J(nn) = pfJ(nlm(nn,:), Lmax) ! array version of pfJ
        end do
    end
    
    !---------------------------------
    ! EIGENFRAMES
    !---------------------------------

    subroutine nlm_to_eig(nlm, ei,lami, plane)

        ! a2-eigenframe of state

        implicit none
        
        complex(kind=dp), intent(in)      :: nlm(:)
        character*2, intent(in), optional :: plane ! ['ij'|'xy'|'xz'|'yz'|'dl']
        real(kind=dp), intent(out)        :: ei(3,3), lami(3) ! ei[i,xyz], lami[i] for eigenpair i=1,2,3

        call a2_to_eig(a2(nlm), ei,lami, plane)
    end

    subroutine nlm_to_eig_arr(nlm, ei,lami, plane)
    
        ! a2-eigenframe of *array* of states

        implicit none
        
        complex(kind=dp), intent(in)      :: nlm(:,:)
        character*2, intent(in), optional :: plane
        real(kind=dp), intent(out)        :: ei(size(nlm,1),3,3), lami(size(nlm,1),3) ! ei[n,i,xyz], lami[n,i] for eigenpair i=1,2,3 of state (nlm)_n

        do nn = 1,size(nlm,1)
            call nlm_to_eig(nlm(nn,:), ei(nn,:,:),lami(nn,:), plane)
        end do
    end

    subroutine a2_to_eig(A, ei,lami, plane_opt)
    
        ! a2-eigenframe

        implicit none
        integer, parameter                :: n = 3
        real(kind=dp), intent(in)         :: A(n,n)
        character*2, intent(in), optional :: plane_opt ! ['ij'|'xy'|'xz'|'yz'|'dl']
        character*2                       :: plane
        real(kind=dp), intent(out)        :: ei(n,n), lami(n) ! ei[i,xyz], lami[i] for eigenpair i=1,2,3
        
        real(kind=dp) :: e1(n),e2(n),e3(n)
        integer       :: k, sort(n), Imax
        
        plane = 'ij'
        if (present(plane_opt)) then
            if (len_trim(plane_opt) > 0) plane = plane_opt
        end if
        
        call eig3(A, e1,e2,e3, lami) ! largest eigenvalue pair first
        ei(1,:) = e1
        ei(2,:) = e2
        ei(3,:) = e3
        
        if (plane == 'ij') then
            sort = [1,2,3] ! no sorting required
        else
            if (plane == 'xy') then
                k = 3 ! z is the out-of-plane direction 
            else if (plane == 'xz') then
                k = 2 ! y is the out-of-plane direction
            else if (plane == 'yz') then
                k = 1 ! x is the out-of-plane direction
            else if (plane == 'dl') then
                k = 3 ! z is the out-of-plane direction        
            else
                print *, 'plane=', plane
                stop 'specfab error: a2_to_eig(A, plane) argument "plane" was not any of the permitted ij,xy,xz,yz,dl'
            end if

            Imax = maxloc(abs(ei(:,k)), 1)
            if (Imax==1) sort = [2,3,1] ! e1 is out-of-plane
            if (Imax==2) sort = [1,3,2] ! e2 is out-of-plane
            if (Imax==3) sort = [1,2,3] ! e3 is out-of-plane
            
            if (plane == 'dl') then
                ! First entry should be eigenvector with largest x-component, then largest y-component, then z-component.
                if (abs(ei(sort(1),1)) < abs(ei(sort(2),1))) then
                    ! is e1,x < e2,x ? then swap entries 1 and 2
                    sort = [sort(2), sort(1), sort(3)]
                end if
            end if
        end if
        
        ! Apply sorting
        ei(:,:) = ei(sort,:)
        lami(:) = lami(sort)
    end
    
    subroutine a2_to_eig_arr(A, ei,lami, plane)
    
        ! a2-eigenframe of *array* of states

        implicit none
        
        real(kind=dp), intent(in)         :: A(:,:,:)
        character*2, intent(in), optional :: plane ! ['ij'|'xy'|'xz'|'yz'|'dl']
        real(kind=dp), intent(out)        :: ei(size(A,1),3,3), lami(size(A,1),3) ! ei[n,i,xyz], lami[n,i] for eigenpair i=1,2,3 of state (nlm)_n

        do nn = 1,size(A,1)
            call a2_to_eig(A(nn,:,:), ei(nn,:,:),lami(nn,:), plane)
        end do
    end
   
    subroutine eig3(M, e1,e2,e3, eigvals)

        ! Eigenpairs of symmetric real-valued 3x3 matrix (largest eigenvalue first)

        implicit none
        integer, parameter         :: n = 3, l = 3*n-1 ! l = min. workspace for dsyev()
        real(kind=dp), intent(in)  :: M(n,n)
        real(kind=dp), intent(out) :: e1(n),e2(n),e3(n), eigvals(n)
        real(kind=dp)              :: A(n,n), work(l)
        integer                    :: inf

        A = M ! dsyev() overwrites input matrix with eigenvectors
        call dsyev('V','U',n,A,n,eigvals,work,l,inf)
        if (inf /= 0) stop 'specfab error: eig3(): dsyev() failed'
        e1 = A(:,3)
        e2 = A(:,2)
        e3 = A(:,1)
        eigvals = eigvals(n:1:-1) ! dsyev() returns ascending order, we want largest first
    end

    subroutine eig2(M, e1,e2, eigvals)

        ! Eigenpairs of symmetric real-valued 2x2 matrix (largest eigenvalue first)

        implicit none
        integer, parameter         :: n = 2, l = 3*n-1 ! l = min. workspace for dsyev()
        real(kind=dp), intent(in)  :: M(n,n)
        real(kind=dp), intent(out) :: e1(n),e2(n), eigvals(n)
        real(kind=dp)              :: A(n,n), work(l)
        integer                    :: inf

        A = M ! dsyev() overwrites input matrix with eigenvectors
        call dsyev('V','U',n,A,n,eigvals,work,l,inf)
        if (inf /= 0) stop 'specfab error: eig2(): dsyev() failed'
        e1 = A(:,2)
        e2 = A(:,1)
        eigvals = eigvals(n:1:-1) ! dsyev() returns ascending order, we want largest first
    end

    function pqframe(ei) result(pq)

        ! Rotated a2 eigenframe

        implicit none
        real(kind=dp), intent(in) :: ei(3,3)
        real(kind=dp)             :: pq(3,3)

        pq(1,:) = (ei(1,:)+ei(2,:))/sqrt(2.0d0) 
        pq(2,:) = (ei(1,:)-ei(2,:))/sqrt(2.0d0) 
        ! cross product
        pq(3,1) = pq(1,2) * pq(2,3) - pq(1,3) * pq(2,2)
        pq(3,2) = pq(1,3) * pq(2,1) - pq(1,1) * pq(2,3)
        pq(3,3) = pq(1,1) * pq(2,2) - pq(1,2) * pq(2,1)
    end

    subroutine a4_eigentensors(nlm, Q1,Q2,Q3,Q4,Q5,Q6, eigvals6)  

        implicit none        
        complex(kind=dp), intent(in) :: nlm(:)
        real(kind=dp)                :: M(6,6)
        real(kind=dp), intent(out)   :: Q1(3,3),Q2(3,3),Q3(3,3),Q4(3,3),Q5(3,3),Q6(3,3)
        
        integer, parameter :: n = 6
        real(kind=dp), intent(out) :: eigvals6(n)
        integer            :: inf
        integer, parameter :: l6=n*n-1
        real(kind=dp)      :: work6(l6)
        
        M = a4_to_mmat(a4(nlm)) ! 6x6
        call dsyev('V','U',n,M,n,eigvals6,work6,l6,inf)
        Q1 = mvec_to_mat(M(:,1)) 
        Q2 = mvec_to_mat(M(:,2)) 
        Q3 = mvec_to_mat(M(:,3)) 
        Q4 = mvec_to_mat(M(:,4))
        Q5 = mvec_to_mat(M(:,5))
        Q6 = mvec_to_mat(M(:,6))
    end
    
    !---------------------------------
    ! DIAGNOSTICS
    !---------------------------------
    
    function nlm_isvalid(nhat20, nhat40) result(isvalid)
        
        ! Test whether normalized, low-order nlm components are within eigenvalue bounds
        
        implicit none
        
        complex(kind=dp), intent(in) :: nhat20(:), nhat40(:) 
!        integer                      :: N = 
        logical                      :: isvalid(size(nhat20)), isvalid_a2, idvalid_a4
        
        complex(kind=dp)             :: nlm(L4len)
        real(kind=dp)                :: ei(3,3), a2_eigvals(3)
        real(kind=dp)                :: Q1(3,3),Q2(3,3),Q3(3,3),Q4(3,3),Q5(3,3),Q6(3,3), a4_eigvals(6)

        do ii=1,size(nhat20)
            nlm(:) = 0.0d0
            nlm(1) = 1.0d0
            nlm(IL0(2)) = nhat20(ii)
            nlm(IL0(4)) = nhat40(ii)
            
            call nlm_to_eig(nlm, ei, a2_eigvals)
            isvalid_a2 = (maxval(a2_eigvals) < 1.0d0) .and. (minval(a2_eigvals) > 0.0d0) ! a2 eigenvalues are within bounds
            
            call a4_eigentensors(nlm, Q1,Q2,Q3,Q4,Q5,Q6, a4_eigvals)  
            idvalid_a4 = (maxval(a4_eigvals) < 1.0d0) .and. (minval(a4_eigvals) > 0.0d0) ! a4 eigenvalues are within bounds
            
            isvalid(ii) = isvalid_a2 .and. idvalid_a4
        end do                
    end 
    
    function apply_bounds(nlm) result (nlm_bounded)
    
        ! The state nlm is bounded in the sense that its angular power spectrum S(l) cannot exceed that of the delta function.
        ! This function adjusts nlm, if needed, such that nlm is consistent with delta function bounds for components l=2,4 (for all m).
        ! For transient problems, this usually (combined with regularization) gives numerically stable and well-behaved fabric evolution.
        
        implicit none

        complex(kind=dp), intent(in) :: nlm(:)
        complex(kind=dp)             :: nlm_bounded(size(nlm))
        real(kind=dp)                :: S0, S2_rel, S4_rel 
        
        nlm_bounded = nlm
            
        S0 = real(nlm(1))**2 ! m=0 components are real by definition
        S2_rel = Sl(nlm,2)/S0
        S4_rel = Sl(nlm,4)/S0
        
        if (S2_rel > 1.0d0) then
            ! if S(2) > S_delta(2), then scale n2m such that S(2) = S_delta(2) (ensures a2 eigen values are correctly bounded: 0 <= lam1,lam2,lam3 <= 1)
            nlm_bounded(L2rng) = nlm(L2rng) / sqrt(S2_rel) 
        end if
        
        if (S4_rel > 1.0d0) then
            ! if S(4) > S_delta(4), then scale n4m such that S(4) = S_delta(4)
            nlm_bounded(L4rng) = nlm(L4rng) / sqrt(S4_rel)
        end if
    end
    
    
end module state
