! N. M. Rathmann <rathmann@nbi.ku.dk>, 2025-

! Irreducible (spherical) tensor representations and support, including Mandel representations

module irrep

    use constants

    implicit none
    
    ! Spherical components of c and c^k = c(x)...(x)c (k-fold) are Y_l^m times the factors (index = l)
    !   c: r1,   c^2: a0, a2,   c^4: b0, b2, b4,   c^6: c0, c2, c4, c6,   c^8: d0, d2, d4, d6, d8

    real(kind=dp), parameter, private :: s4pi = sqrt(4*Pi) ! common factor
    
    real(kind=dp), parameter, private :: r1 = s4pi/sqrt(3.0d0)
    
    real(kind=dp), parameter, private :: a0 = -s4pi/sqrt(3.0d0)
    real(kind=dp), parameter, private :: a2 = sqrt(2.0d0/15)*s4pi
    
    real(kind=dp), parameter, private :: b0 = s4pi/sqrt(5.0d0)
    real(kind=dp), parameter, private :: b2 = -sqrt(4.0d0/35)*s4pi
    real(kind=dp), parameter, private :: b4 = sqrt(8.0d0/35)*s4pi/3
    
    real(kind=dp), parameter, private :: c0 = -s4pi/sqrt(7.0d0)
    real(kind=dp), parameter, private :: c2 = sqrt(2.0d0/21)*s4pi
    real(kind=dp), parameter, private :: c4 = -sqrt(8.0d0/231)*s4pi
    real(kind=dp), parameter, private :: c6 = sqrt(16.0d0/3003)*s4pi
    
    real(kind=dp), parameter, private :: d0 = s4pi/3
    real(kind=dp), parameter, private :: d2 = -sqrt(8.0d0/99)*s4pi
    real(kind=dp), parameter, private :: d4 = sqrt(16.0d0/429)*s4pi
    real(kind=dp), parameter, private :: d6 = -sqrt(64.0d0/6435)*s4pi
    real(kind=dp), parameter, private :: d8 = sqrt(128.0d0/109395)*s4pi

    real(kind=dp), parameter, private :: s = sqrt(2.0d0) ! shorthand for Mandel routines
    
    integer, parameter :: dummy_irrep = 0 ! avoid f2py skip
    
contains

    !---------------------------------
    ! TENSOR PARTS
    !---------------------------------

    function sympart(A) result(As)

        ! Symmetric part of matrix A

        implicit none
        real(kind=dp), intent(in) :: A(3,3)
        real(kind=dp)             :: As(3,3)

        As = (A + transpose(A))/2
    end

    function skewpart(A) result(Aa)

        ! Antisymmetric part of matrix A

        implicit none
        real(kind=dp), intent(in) :: A(3,3)
        real(kind=dp)             :: Aa(3,3)

        Aa = (A - transpose(A))/2
    end

    function devpart(A) result(Ad)

        ! Deviatoric (symmetric traceless) part of matrix A

        implicit none
        real(kind=dp), intent(in) :: A(3,3)
        real(kind=dp)             :: Ad(3,3)

        Ad = sympart(A) - (A(x,x)+A(y,y)+A(z,z))/3*identity
    end

    function devdyad(a,b) result(D)

        ! Deviatoric part of the outer product a(x)b of vectors a and b.
        ! E.g. a=b gives uniaxial compression/extension along a, and a perpendicular to b gives simple shear in the a--b plane.

        implicit none
        real(kind=dp), intent(in) :: a(3), b(3)
        real(kind=dp)             :: D(3,3)

        D = devpart(spread(a,2,3)*spread(b,1,3)) ! a(x)b
    end

    function vorticity(omg) result(w)

        ! Vorticity vector w of spin tensor omg, defined by omg.c = w x c (only the antisymmetric part of omg contributes)

        implicit none
        real(kind=dp), intent(in) :: omg(3,3)
        real(kind=dp)             :: w(3), Wa(3,3)

        Wa = skewpart(omg)
        w = (/ Wa(z,y), Wa(x,z), Wa(y,x) /)
    end
    
    !---------------------------------
    ! SPHERICAL COMPONENTS OF VECTORS AND MATRICES
    !---------------------------------

    function vec_to_sph(a) result(a1)

        ! Spherical components a_1^m of vector a (m=-1,0,+1): a_1^{+-1} = -+(a_x +- i*a_y)/sqrt(2), a_1^0 = a_z

        implicit none
        real(kind=dp), intent(in) :: a(3)
        complex(kind=dp)          :: a1(-1:1)

        a1 = (/ (a(x)-i*a(y))/sqrt(2.0d0), cmplx(a(z),0.0d0,kind=dp), -(a(x)+i*a(y))/sqrt(2.0d0) /)
    end

    function mat_to_sph0(A) result(A0)

        ! Rank-0 spherical component A_0^0 = -tr(A)/sqrt(3) of matrix A (isotropic part)

        implicit none
        real(kind=dp), intent(in) :: A(3,3)
        complex(kind=dp)          :: A0

        A0 = -(A(x,x)+A(y,y)+A(z,z))/sqrt(3.0d0)
    end

    function mat_to_sph1(A) result(A1)

        ! Rank-1 spherical components A_1^m of matrix A (m=-1,0,+1; antisymmetric part)

        implicit none
        real(kind=dp), intent(in) :: A(3,3)
        complex(kind=dp)          :: A1(-1:1)

        A1(-1) = 0.5d0*(A(z,x)-A(x,z) + i*(A(y,z)-A(z,y)))
        A1( 0) = i/sqrt(2.0d0)*(A(x,y)-A(y,x))
        A1(+1) = 0.5d0*(A(z,x)-A(x,z) - i*(A(y,z)-A(z,y)))
    end

    function mat_to_sph2(A) result(A2)

        ! Rank-2 spherical components A_2^m of matrix A (m=-2,...,2; symmetric traceless part)

        implicit none
        real(kind=dp), intent(in) :: A(3,3)
        complex(kind=dp)          :: A2(-2:2)

        A2(-2) = +0.5d0*(A(x,x)-A(y,y) - i*(A(x,y)+A(y,x)))
        A2(-1) = +0.5d0*(A(x,z)+A(z,x) - i*(A(y,z)+A(z,y)))
        A2( 0) = (2*A(z,z)-A(x,x)-A(y,y))/sqrt(6.0d0)
        A2(+1) = -0.5d0*(A(x,z)+A(z,x) + i*(A(y,z)+A(z,y)))
        A2(+2) = +0.5d0*(A(x,x)-A(y,y) + i*(A(x,y)+A(y,x)))
    end

    !---------------------------------
    ! OUTER PRODUCT OF DEVIATORIC TENSORS
    !---------------------------------

    function devdev_to_sph(A, l) result(C)

        ! Rank-l spherical components [A(x)A]_l^m of the outer product of deviatoric (symmetric traceless) matrix A with itself (m=-l,...,l).
        ! Only l=0,2,4 are nonzero since A(x)A is symmetric under exchange of the two factors.

        implicit none
        real(kind=dp), intent(in) :: A(3,3)
        integer, intent(in)       :: l
        complex(kind=dp)          :: C(-l:l), Am(-2:2)

        C = 0.0d0

        select case (l)
            case (0)
                C(0) = sum(A*A)/sqrt(5.0d0) ! A:A/sqrt(5)

            case (2)
                C = -2*sqrt(3.0d0/7)*mat_to_sph2(matmul(A,A)) ! proportional to symmetric traceless part of A.A

            case (4)
                Am = mat_to_sph2(A)
                C(-4) = Am(-2)**2
                C(-3) = sqrt(2.0d0)*Am(-2)*Am(-1)
                C(-2) = sqrt(6.0d0/7)*Am(-2)*Am(0) + 2/sqrt(7.0d0)*Am(-1)**2
                C(-1) = sqrt(2.0d0/7)*Am(-2)*Am(+1) + 2*sqrt(3.0d0/7)*Am(-1)*Am(0)
                C( 0) = 2/sqrt(70.0d0)*(Am(+2)*Am(-2) + 4*Am(+1)*Am(-1) + 3*Am(0)**2)
                C(+1) = sqrt(2.0d0/7)*Am(+2)*Am(-1) + 2*sqrt(3.0d0/7)*Am(+1)*Am(0)
                C(+2) = sqrt(6.0d0/7)*Am(+2)*Am(0) + 2/sqrt(7.0d0)*Am(+1)**2
                C(+3) = sqrt(2.0d0)*Am(+2)*Am(+1)
                C(+4) = Am(+2)**2

            case (1,3)
                ! odd-l components vanish

            case default
                stop 'specfab error: devdev_to_sph(): rank l must be between 0 and 4'
        end select
    end

    function devdev_sym_to_sph(A, l) result(V)

        ! Rank-l spherical components V_l^m of the fully symmetric part of A(x)A, for deviatoric matrix A (m=-l,...,l).
        ! Normalized such that sum_{l,m} |V_l^m|^2 equals the squared norm of the fully symmetric part.

        implicit none
        real(kind=dp), intent(in) :: A(3,3)
        integer, intent(in)       :: l
        complex(kind=dp)          :: V(-l:l)
        real(kind=dp), parameter  :: wl(0:4) = (/ 2.0d0/3, 0.0d0, sqrt(2.0d0)/3, 0.0d0, 1.0d0 /) ! weight of each rank l

        V = devdev_to_sph(A, l) ! stops if l is out of range
        V = wl(l)*V
    end

    !---------------------------------
    ! STRUCTURE TENSORS
    !---------------------------------

    ! ev_cksph(nlm) returns the spherical components f_l*<Y_l^m> of the k-th order structure tensor <c^k> for CPO state nlm (l=0,2,...,k; ordered as nlm),
    ! where f_l are the factors of c^k above and <Y_l^m> = conj(n_l^m)/(sqrt(4*Pi)*n_0^0).
    ! The denominator normalizes the distribution to integrate to one; this does nothing if nlm is already normalized (n_0^0 = 1/sqrt(4*Pi)).

    function ev_c2sph(nlm) result(A)

        ! Spherical components A_l^m = a_l*<Y_l^m> of <c^2> (l=0,2)

        implicit none
        complex(kind=dp), intent(in) :: nlm(:)
        complex(kind=dp)             :: A(L2len)

        if (size(nlm) < L2len) stop 'specfab error: ev_c2sph(): nlm must be truncated at L >= 2'

        A(L0rng) = a0*conjg(nlm(L0rng))
        A(L2rng) = a2*conjg(nlm(L2rng))
        A = A/(s4pi*real(nlm(L0rng)))
    end

    function ev_c4sph(nlm) result(B)

        ! Spherical components B_l^m = b_l*<Y_l^m> of <c^4> (l=0,2,4)

        implicit none
        complex(kind=dp), intent(in) :: nlm(:)
        complex(kind=dp)             :: B(L4len)

        if (size(nlm) < L4len) stop 'specfab error: ev_c4sph(): nlm must be truncated at L >= 4'

        B(L0rng) = b0*conjg(nlm(L0rng))
        B(L2rng) = b2*conjg(nlm(L2rng))
        B(L4rng) = b4*conjg(nlm(L4rng))
        B = B/(s4pi*real(nlm(L0rng)))
    end

    function ev_c6sph(nlm) result(C)

        ! Spherical components C_l^m = c_l*<Y_l^m> of <c^6> (l=0,2,4,6)

        implicit none
        complex(kind=dp), intent(in) :: nlm(:)
        complex(kind=dp)             :: C(L6len)

        if (size(nlm) < L6len) stop 'specfab error: ev_c6sph(): nlm must be truncated at L >= 6'

        C(L0rng) = c0*conjg(nlm(L0rng))
        C(L2rng) = c2*conjg(nlm(L2rng))
        C(L4rng) = c4*conjg(nlm(L4rng))
        C(L6rng) = c6*conjg(nlm(L6rng))
        C = C/(s4pi*real(nlm(L0rng)))
    end

    function ev_c8sph(nlm) result(D)

        ! Spherical components D_l^m = d_l*<Y_l^m> of <c^8> (l=0,2,4,6,8)

        implicit none
        complex(kind=dp), intent(in) :: nlm(:)
        complex(kind=dp)             :: D(L8len)

        if (size(nlm) < L8len) stop 'specfab error: ev_c8sph(): nlm must be truncated at L >= 8'

        D(L0rng) = d0*conjg(nlm(L0rng))
        D(L2rng) = d2*conjg(nlm(L2rng))
        D(L4rng) = d4*conjg(nlm(L4rng))
        D(L6rng) = d6*conjg(nlm(L6rng))
        D(L8rng) = d8*conjg(nlm(L8rng))
        D = D/(s4pi*real(nlm(L0rng)))
    end

    ! sph_to_ak(X) returns the Cartesian components of any fully symmetric rank-k tensor from its spherical components X_l^m (l=0,2,...,k; ordered as nlm),
    ! e.g. <c^k> from ev_cksph(nlm). X must represent a real tensor, X_l^{-m} = (-1)^m conj(X_l^m), since only m>=0 components are used.
    ! The function bodies are generated by include/make_irrep_sph_to_ak.py

    function sph_to_a2(A) result(ak)

        ! Rank-2 tensor from its spherical components A_l^m (l=0,2)

        implicit none
        complex(kind=dp), intent(in) :: A(L2len)
        real(kind=dp)                :: ak(3,3), u(0:2,0:2)

        include "include/irrep_sph_to_a2__body.inc"
        ak = reshape(symfill(u, 2, 3**2), [3,3])
    end

    function sph_to_a4(B) result(ak)

        ! Rank-4 tensor from its spherical components B_l^m (l=0,2,4)

        implicit none
        complex(kind=dp), intent(in) :: B(L4len)
        real(kind=dp)                :: ak(3,3,3,3), u(0:4,0:4)

        include "include/irrep_sph_to_a4__body.inc"
        ak = reshape(symfill(u, 4, 3**4), [3,3,3,3])
    end

    function sph_to_a6(C) result(ak)

        ! Rank-6 tensor from its spherical components C_l^m (l=0,2,4,6)

        implicit none
        complex(kind=dp), intent(in) :: C(L6len)
        real(kind=dp)                :: ak(3,3,3,3,3,3), u(0:6,0:6)

        include "include/irrep_sph_to_a6__body.inc"
        ak = reshape(symfill(u, 6, 3**6), [3,3,3,3,3,3])
    end

    function sph_to_a8(D) result(ak)

        ! Rank-8 tensor from its spherical components D_l^m (l=0,2,4,6,8)

        implicit none
        complex(kind=dp), intent(in) :: D(L8len)
        real(kind=dp)                :: ak(3,3,3,3,3,3,3,3), u(0:8,0:8)

        include "include/irrep_sph_to_a8__body.inc"
        ak = reshape(symfill(u, 8, 3**8), [3,3,3,3,3,3,3,3])
    end

    function symfill(u, k, n) result(akflat) ! nopy

        ! Flattened entries of fully symmetric rank-k tensor, where u(nx,ny) is the entry with nx x-indices, ny y-indices, and k-nx-ny z-indices.
        ! The ordering of the 3^k entries is irrelevant since the tensor is invariant to index permutations.

        implicit none
        integer, intent(in)       :: k, n
        real(kind=dp), intent(in) :: u(0:k,0:k)
        real(kind=dp)             :: akflat(n) ! = 3**k ALWAYS; passed as argument in stead of specifying dimension(3**k) for f2py support
        integer                   :: q, nx, ny, ii, nn

        do nn = 0, n-1
            q = nn
            nx = 0
            ny = 0
            do ii = 1, k ! count x- and y-indices, i.e. base-3 digits 0 and 1 of nn
                if (mod(q,3) == 0) nx = nx+1
                if (mod(q,3) == 1) ny = ny+1
                q = q/3
            end do
            akflat(nn+1) = u(nx,ny)
        end do
    end

    !---------------------------------
    ! RESOLVED SHEAR STRESS
    !---------------------------------

    function deformability(tau) result(dlm)

        ! Expansion coefficients d_l^m of the deformability D(c) = sum_{l,m} d_l^m Y_l^m(c), for deviatoric stress tensor tau, where
        ! D = [(tauh.tauh):c^2 - tauh:c^4:tauh]/(1/5) is the basal-plane RSS squared relative to that of isotropic ice, and tauh = tau/sqrt(tau:tau)

        implicit none
        real(kind=dp), intent(in) :: tau(3,3)
        complex(kind=dp)          :: dlm(L4len) ! ordered as nlm, l<=4
        real(kind=dp)             :: tauh(3,3), T(3,3)
        complex(kind=dp)          :: V0(0:0), V2(-2:2), V4(-4:4)

        tauh = tau/sqrt(sum(tau*tau)) ! normalized stress deviator
        T = matmul(tauh,tauh)

        ! Only the fully symmetric part of tauh(x)tauh contributes to tauh:c^4:tauh
        V0 = devdev_sym_to_sph(tauh, 0)
        V2 = devdev_sym_to_sph(tauh, 2)
        V4 = devdev_sym_to_sph(tauh, 4)

        ! D = 5*(T:c^2 - V::c^4), where each contraction is a sum over conj(tensor component) times (c^n component)
        dlm(L0rng) = 5*(a0*conjg(mat_to_sph0(T)) - b0*conjg(V0(0)))
        dlm(L2rng) = 5*(a2*conjg(mat_to_sph2(T)) - b2*conjg(V2))
        dlm(L4rng) = 5*(                         - b4*conjg(V4))
    end

    function ev_deformability(nlm, tau) result(D)

        ! CPO-averaged deformability <D> = sum_{l,m} d_l^m conj(n_l^m), for CPO state nlm and deviatoric stress tensor tau.
        ! nlm is normalized so that the distribution integrates to one; this does nothing if nlm is already normalized (n_0^0 = 1/sqrt(4*Pi)).
        ! Only l<=4 terms contribute, so higher-order coefficients of nlm are ignored.

        implicit none
        complex(kind=dp), intent(in) :: nlm(:)
        real(kind=dp), intent(in)    :: tau(3,3)
        real(kind=dp)                :: D
        complex(kind=dp)             :: dlm(L4len)

        if (size(nlm) < L4len) stop 'specfab error: ev_deformability(): nlm must be truncated at L >= 4'

        dlm = deformability(tau)
        D = real(sum(dlm*conjg(nlm(1:L4len))))/(s4pi*real(nlm(L0rng)))
        D = max(D, 0.0d0) ! just in case it falls below zero by machine precision
    end

    !!! ARRAY VERSIONS !!!
    
!    function deformability_arr(tau) result(dlm)
!        implicit none
!        real(kind=dp), intent(in) :: tau(:,:,:) ! version for list of input tensors
!        complex(kind=dp)          :: dlm(size(tau,1),L4len)
!        integer                   :: nn
!        do nn = 1,size(tau,1); dlm(nn,:) = deformability(tau(nn,:,:)); end do
!    end

    !---------------------------------
    ! POTENTIALS OF C-AXIS ROTATION
    !---------------------------------

    ! The c-axis velocity is dc/dt = -grad(U) - c x grad(H), where grad is the angular gradient on S^2.
    ! Below are the expansion coefficients of: 
    !   - U = sum_{l,m} u_l^m Y_l^m (gradient flow) 
    !   - H = sum_{l,m} h_l^m Y_l^m (streamline flow)

    function potential_SROT(eps) result(ulm)

        ! Expansion coefficients u_l^m of the strain-induced rotation potential U = eps:c^2/2 (director method), for strain-rate tensor eps.

        implicit none
        real(kind=dp), intent(in) :: eps(3,3)
        complex(kind=dp)          :: ulm(L2len) ! ordered as nlm, l<=2

        ulm = 0.0d0
        ulm(L2rng) = 0.5d0*a2*conjg(mat_to_sph2(eps)) ! only nonzero are u_2^m since eps is traceless
    end

    function potential_CROT(omg) result(hlm)

        ! Expansion coefficients h_l^m of the co-rotation potential H = w.c, for spin tensor omg with vorticity vector w.

        implicit none
        real(kind=dp), intent(in) :: omg(3,3)
        complex(kind=dp)          :: hlm(L1len) ! ordered as nlm, l<=1

        hlm = 0.0d0
        hlm(L1rng) = r1*conjg(vec_to_sph(vorticity(omg))) ! h_1^m are the only nonzero coefficients
    end

    function potential_DDRX(tau) result(ulm)

        ! Expansion coefficients u_l^m of the DDRX gradient-flow potential U = -Gamma*D, excluding the rate factor Gamma, for deviatoric stress tensor tau.
        ! That is, u_l^m = -d_l^m; all l<=4 coefficients are nonzero.

        implicit none
        real(kind=dp), intent(in) :: tau(3,3)
        complex(kind=dp)          :: ulm(L4len) ! ordered as nlm, l<=4

        ulm = -deformability(tau)
    end
    
    !!! ARRAY VERSIONS !!!
    
!    function potential_SROT_arr(eps) result(ulm)
!        implicit none
!        real(kind=dp), intent(in) :: eps(:,:,:) ! version for list of input tensors
!        complex(kind=dp)          :: ulm(size(eps,1),L2len)
!        integer                   :: nn
!        do nn = 1,size(eps,1); ulm(nn,:) = potential_SROT(eps(nn,:,:)); end do
!    end
!    
!    function potential_CROT_arr(omg) result(hlm)
!        implicit none
!        real(kind=dp), intent(in) :: omg(:,:,:) ! version for list of input tensors
!        complex(kind=dp)          :: hlm(size(omg,1),L1len)
!        integer                   :: nn
!        do nn = 1,size(omg,1); hlm(nn,:) = potential_CROT(omg(nn,:,:)); end do
!    end
!    
!    function potential_DDRX_arr(tau) result(ulm)
!        implicit none
!        real(kind=dp), intent(in) :: tau(:,:,:) ! version for list of input tensors
!        complex(kind=dp)          :: ulm(size(tau,1),L4len)
!        integer                   :: nn
!        do nn = 1,size(tau,1); ulm(nn,:) = potential_DDRX(tau(nn,:,:)); end do
!    end
    
    !---------------------------------
    ! MANDEL FORMS
    !---------------------------------
    
    ! 3x3
    
    function mat_to_mvec(M) result (v)

        ! Symmetric 3x3 matrix to 6x1 Mandel vector (mvec)

        implicit none
        real(kind=dp), intent(in) :: M(3,3) 
        real(kind=dp)             :: v(6) 
        
        v(:) = (/ M(1,1), M(2,2), M(3,3), s*M(2,3), s*M(1,3), s*M(1,2) /)
    end

    function mvec_to_mat(v) result (M)
        
        ! 6x1 Mandel vector (mvec) to symmetric 3x3 matrix
        
        implicit none
        real(kind=dp), intent(in) :: v(6) 
        real(kind=dp)             :: M(3,3) 
        
        M(1,:) = (/ v(1),   v(6)/s, v(5)/s /)
        M(2,:) = (/ v(6)/s, v(2),   v(4)/s /)
        M(3,:) = (/ v(5)/s, v(4)/s, v(3) /)
    end

    ! 3x3x3x3

    function a4_to_mmat(A) result (M)
    
        ! Symmetric 3x3x3x3 tensor to 6x6 Mandel matrix (mmat) -- such as a4 (any tensor with minor symmetries A_ijkl = A_jikl = A_ijlk)

        implicit none
        real(kind=dp), intent(in) :: A(3,3,3,3) 
        real(kind=dp)             :: M(6,6)

        M(1,:) = (/   A(1,1,1,1),   A(1,1,2,2),   A(1,1,3,3), s*A(1,1,2,3), s*A(1,1,1,3), s*A(1,1,1,2) /)
        M(2,:) = (/   A(2,2,1,1),   A(2,2,2,2),   A(2,2,3,3), s*A(2,2,2,3), s*A(2,2,1,3), s*A(2,2,1,2) /)
        M(3,:) = (/   A(3,3,1,1),   A(3,3,2,2),   A(3,3,3,3), s*A(3,3,2,3), s*A(3,3,1,3), s*A(3,3,1,2) /)
        M(4,:) = (/ s*A(2,3,1,1), s*A(2,3,2,2), s*A(2,3,3,3), 2*A(2,3,2,3), 2*A(2,3,1,3), 2*A(2,3,1,2) /)
        M(5,:) = (/ s*A(1,3,1,1), s*A(1,3,2,2), s*A(1,3,3,3), 2*A(1,3,2,3), 2*A(1,3,1,3), 2*A(1,3,1,2) /)
        M(6,:) = (/ s*A(1,2,1,1), s*A(1,2,2,2), s*A(1,2,3,3), 2*A(1,2,2,3), 2*A(1,2,1,3), 2*A(1,2,1,2) /)
    end
    
    function mmat_to_a4(M) result (A)
 
        ! 6x6 Mandel matrix (mmat) to symmetric 3x3x3x3 tensor -- such as a4 (any tensor with minor symmetries A_ijkl = A_jikl = A_ijlk)
 
        implicit none
        real(kind=dp), intent(in) :: M(6,6)
        real(kind=dp)             :: A(3,3,3,3)
        integer, parameter        :: I(3,3) = reshape([1,6,5, 6,2,4, 5,4,3], [3,3]) ! Mandel index of tensor index pair (i,j)
        real(kind=dp), parameter  :: w(6) = (/ 1.0d0, 1.0d0, 1.0d0, s, s, s /)      ! Mandel weight of each Mandel index
        integer                   :: p, q, r, t
 
        do p=1,3; do q=1,3; do r=1,3; do t=1,3
            A(p,q,r,t) = M(I(p,q),I(r,t))/(w(I(p,q))*w(I(r,t)))
        end do; end do; end do; end do
    end
    
    function anticommutator_Mandel(a2) result(L) ! nopy

        ! Mandel form of anti-commutator: {a2,B} := a2.B + tau.B (a2 and B are 3x3, symmetric)

        ! "L" is the 6x6 tensor L = MandelForm[I (x) a2 + a2 (x) I]
        ! ...so that {a2,tau} = MandelVecToMat[L . MandelVec[tau]]
    
        implicit none
        
        real(kind=dp), intent(in) :: a2(3,3)
        real(kind=dp)             :: L(6,6)
        real(kind=dp), parameter  :: s = sqrt(2.0d0)
                                                
        L(1,:) = (/ 2*a2(1,1), 0.0d0, 0.0d0, 0.0d0, s*a2(1,3), s*a2(1,2) /)
        L(2,:) = (/ 0.0d0, 2*a2(2,2), 0.0d0, s*a2(2,3), 0.0d0, s*a2(1,2) /)
        L(3,:) = (/ 0.0d0, 0.0d0, 2*a2(3,3), s*a2(2,3), s*a2(1,3), 0.0d0 /)
        L(4,:) = (/ 0.0d0, s*a2(2,3), s*a2(2,3), a2(2,2)+a2(3,3), a2(1,2), a2(1,3) /)
        L(5,:) = (/ s*a2(1,3), 0.0d0, s*a2(1,3), a2(1,2), a2(1,1)+a2(3,3), a2(2,3) /)
        L(6,:) = (/ s*a2(1,2), s*a2(1,2), 0.0d0, a2(1,3), a2(2,3), a2(1,1)+a2(2,2) /)
    end   
    
    !---------------------------------
    ! VOIGT FORMS
    !---------------------------------
    
    function mat_to_vvec(M) result (v)
 
        ! Symmetric 3x3 matrix to 6x1 Voigt vector (vvec), stress-like convention (off-diagonal components not doubled)
 
        implicit none
        real(kind=dp), intent(in) :: M(3,3)
        real(kind=dp)             :: v(6)
 
        v(:) = (/ M(1,1), M(2,2), M(3,3), M(2,3), M(1,3), M(1,2) /)
    end

    function vvec_to_mat(v) result (M)
        
        ! 6x1 Voigt vector (vvec) to symmetric 3x3 matrix
        
        implicit none
        real(kind=dp), intent(in) :: v(6) 
        real(kind=dp)             :: M(3,3) 
        
        M(1,:) = (/ v(1),   v(6)/1, v(5)/1 /)
        M(2,:) = (/ v(6)/1, v(2),   v(4)/1 /)
        M(3,:) = (/ v(5)/1, v(4)/1, v(3) /)
    end

end module irrep
