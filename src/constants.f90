! N. M. Rathmann <rathmann@nbi.ku.dk>, 2023-

module constants

    implicit none 

    integer, parameter       :: dp = 8 ! Default precision
    real(kind=dp), parameter :: Pi = 3.141592653589793d0

    ! matrix indices (shorthands for readability)
    integer, parameter :: x = 1, y = 2, z = 3 

    ! real and imag units
    complex(kind=dp), parameter :: r = (1,0), i = (0,1) 

    ! orthotropic index tuples
    integer, parameter :: ji(3) = (/2,3,1/)
    integer, parameter :: ki(3) = (/3,1,2/)
    
    ! Voigt pair indices
    integer, parameter :: vi(6) = (/1,2,3,2,1,1/)
    integer, parameter :: wi(6) = (/1,2,3,3,3,2/)
    
    !-------------------
    ! IDENTITY TENSORS
    !-------------------

    real(kind=dp), parameter :: identity(3,3) = reshape([1d0,0d0,0d0, 0d0,1d0,0d0, 0d0,0d0,1d0], [3,3])
    
    real(kind=dp), parameter :: identity_vec6(6) = (/1,1,1, 0,0,0/) ! Mandel/Voigt vectorization of identity
    
    real(kind=dp), parameter :: identity6(6,6) = reshape([1, 0, 0, 0, 0, 0, &
                                                          0, 1, 0, 0, 0, 0, & 
                                                          0, 0, 1, 0, 0, 0, & 
                                                          0, 0, 0, 1, 0, 0, & 
                                                          0, 0, 0, 0, 1, 0, & 
                                                          0, 0, 0, 0, 0, 1], [6,6])
                                                                    
    real(kind=dp), parameter :: identity9(9,9) = reshape([1, 0, 0, 0, 0, 0, 0, 0, 0, &
                                                          0, 1, 0, 0, 0, 0, 0, 0, 0, & 
                                                          0, 0, 1, 0, 0, 0, 0, 0, 0, & 
                                                          0, 0, 0, 1, 0, 0, 0, 0, 0, & 
                                                          0, 0, 0, 0, 1, 0, 0, 0, 0, & 
                                                          0, 0, 0, 0, 0, 1, 0, 0, 0, &
                                                          0, 0, 0, 0, 0, 0, 1, 0, 0, & 
                                                          0, 0, 0, 0, 0, 0, 0, 1, 0, & 
                                                          0, 0, 0, 0, 0, 0, 0, 0, 1], [9,9])

    !-------------------
    ! STATE VECTOR
    !-------------------
    
    integer, parameter :: Lcapmax = 20 ! *** Hard limit of truncation in specfab ***
    
    integer, private :: ii,ll,mm ! loop indices
    
    ! Length of nlm state vector for a given L
    integer, parameter :: nlm_lenvec(0:Lcapmax) = [((ll+1)*(ll+2)/2, ll=0, Lcapmax, 1)] ! nlm length for a given L: sum_{l=0}^L (2*l+1) **for even l** = sum_{l=0}^{L/2} (4*l+1) = (L+1)*(L+2)/2
    integer, parameter :: nlm_lenmax = int( (Lcapmax+1)*(Lcapmax+2)/2 ) ! explicitly written for f2py support
!    integer, parameter :: nlm_lenvec(0:Lcapmax) = (/1, 3, 6, 10, 15, 21, 28, 36, 45, 55, 66, 78, 91, 105, 120, 136, 153, 171, 190, 210, 231/) ! for Lcapmax = 20
!    integer, parameter :: nlm_lenmax = 231

    ! Shorthands
    integer, parameter :: L2len  = int( (2+1)*(2+2)/2 ) ! explicitly written for f2py support
    integer, parameter :: L4len  = int( (4+1)*(4+2)/2 )
    integer, parameter :: L6len  = int( (6+1)*(6+2)/2 )
    integer, parameter :: L8len  = int( (8+1)*(8+2)/2 )
    integer, parameter :: L10len = int( (10+1)*(10+2)/2 )
    integer, parameter :: L12len = int( (12+1)*(12+2)/2 )
    
    ! Degree and order (l,m) of a given state vector entry n_l^m
    integer, parameter :: lm(2,nlm_lenmax) = reshape([( (ll,mm, mm=-ll,ll), ll=0,  Lcapmax,2)], [2,nlm_lenmax])

    !-------------------
    ! STATE VECTOR *INDEXING*
    !-------------------

    ! Index of n_l^-l for a given l
    integer, parameter :: IL(0:Lcapmax)  = [( nlm_lenvec(ll)-(2*ll+1)+1, ll=0, Lcapmax, 1)] 
    
    ! Index of n_l^0 for a given l
    integer, parameter :: IL0(0:Lcapmax) = [( IL(ll)+ll, ll=0, Lcapmax, 1)] 
    ! ...shortcuts
    integer, parameter :: I20 = IL0(2) 
    integer, parameter :: I40 = IL0(4)
    integer, parameter :: I60 = IL0(6)
    integer, parameter :: I80 = IL0(8)

    ! Slice extraction
    integer, parameter :: L0rng      = 1
    integer, parameter :: L2rng(5)   = [(ii, ii=IL(2),  IL(4)-1,  1)] ! nlm(L2rng) = [n_2^-2, n_2^-1, n_2^0, n_2^1, n_2^2]
    integer, parameter :: L4rng(9)   = [(ii, ii=IL(4),  IL(6)-1,  1)]
    integer, parameter :: L6rng(13)  = [(ii, ii=IL(6),  IL(8)-1,  1)]
    integer, parameter :: L8rng(17)  = [(ii, ii=IL(8),  IL(10)-1, 1)]
    integer, parameter :: L10rng(21) = [(ii, ii=IL(10), IL(12)-1, 1)]
    integer, parameter :: L12rng(25) = [(ii, ii=IL(12), IL(14)-1, 1)]

    !-------------------
    ! AUX
    !-------------------
    
    ! Vector spherical harmonic index ranges
    integer, parameter :: L1len    = 1+3
    integer, parameter :: L1rng(3) = (/2,3,4/)
    integer, parameter :: lmQ(2,L1len) = reshape([( (ll,mm, mm=-ll,ll), ll=0,1,1)], [2,L1len])
    
    real(kind=dp), parameter :: snorm = 1/sqrt(4*Pi) ! Component l,m=0,0 that gives normalized distribution

contains
    
    function dummyroutine(x) result(y)
        ! dummy routine to avoid f2py skip 
        implicit none
        integer, intent(in) :: x
        integer             :: y
        y=x
    end

end module constants
