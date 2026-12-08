! N. M. Rathmann <rathmann@nbi.ku.dk> and D. A. Lilien, 2019-

module tensorprod

    use constants

    implicit none

    private :: kern_dinnX2, kern_dinnX4
    
    integer, parameter :: dummy_tensorprod = 0 ! avoid f2py skip

contains

    !------------------------
    ! GENERAL
    !------------------------

    pure function anticommutator(A,B) result(Y)
        ! A.B + B.A
        implicit none
        real(kind=dp), intent(in) :: A(3,3), B(3,3)
        real(kind=dp)             :: Y(3,3)
        Y = matmul(A,B) + matmul(B,A)
    end

    pure function diag(v) result(Y)
        ! create diagonal matrix Y(:,:) with diagonal elements v(:)
        implicit none
        real(kind=dp), intent(in) :: v(:)
        real(kind=dp)             :: Y(size(v),size(v))
        integer                   :: ii
        Y = 0.0d0
        do ii=1,size(v)
            Y(ii,ii) = v(ii)
        end do
    end

    !------------------------
    ! OUTER PRODUCTS
    !------------------------

    pure function outer(a,b) result(P)
        ! a_i b_j = rank-2 tensor, for vectors of any length
        implicit none
        real(kind=dp), intent(in) :: a(:), b(:)
        real(kind=dp)             :: P(size(a),size(b))
        integer                   :: jj
        do jj=1,size(b)
            P(:,jj) = a*b(jj)
        end do
    end

    pure function outer4(a,b,c,d) result(P)
        ! a_i b_j c_k d_l = rank-4 tensor
        implicit none
        real(kind=dp), intent(in) :: a(3), b(3), c(3), d(3)
        real(kind=dp)             :: P(3,3,3,3)
        integer                   :: jj,kk,ll
        do ll=1,3
            do kk=1,3
                do jj=1,3
                    P(:,jj,kk,ll) = a*(b(jj)*c(kk)*d(ll))
                end do
            end do
        end do
    end

    pure function outer6(a,b,c,d,e,f) result(P)
        ! a_i b_j c_k d_l e_m f_n = rank-6 tensor
        implicit none
        real(kind=dp), intent(in) :: a(3), b(3), c(3), d(3), e(3), f(3)
        real(kind=dp)             :: P(3,3,3,3, 3,3), Q(3,3,3,3)
        integer                   :: mm,nn
        Q = outer4(a,b,c,d)
        do nn=1,3
            do mm=1,3
                P(:,:,:,:,mm,nn) = Q*(e(mm)*f(nn))
            end do
        end do
    end

    pure function outermat(A,B) result(P)
        ! A_ij B_kl = rank-4 tensor
        implicit none
        real(kind=dp), intent(in) :: A(3,3), B(3,3)
        real(kind=dp)             :: P(3,3,3,3)
        integer                   :: kk,ll
        do ll=1,3
            do kk=1,3
                P(:,:,kk,ll) = A*B(kk,ll)
            end do
        end do
    end

    !------------------------
    ! INNER PRODUCTS
    !------------------------

    ! Double inner products contract the innermost index pairs: A_...ij B_ji...
    ! dinn, dinn42, dinn44 are written out for speed; higher ranks use the private kernels below.

    pure function sinn13(x, F) result(Y)
        ! Y_jk = x_i F_ijk
        implicit none
        real(kind=dp), intent(in) :: x(:), F(:,:,:)
        real(kind=dp)             :: Y(3,3)
        integer                   :: jj,kk
        do kk=1,3
            do jj=1,3
                Y(jj,kk) = dot_product(x, F(:,jj,kk))
            end do
        end do
    end

    pure function dinn(A,B) result(y)
        ! A_ij B_ji = scalar
        implicit none
        real(kind=dp), intent(in) :: A(3,3), B(3,3)
        real(kind=dp)             :: y
        y = A(1,1)*B(1,1) + A(2,2)*B(2,2) + A(3,3)*B(3,3) &
          + A(1,2)*B(2,1) + A(2,1)*B(1,2) &
          + A(1,3)*B(3,1) + A(3,1)*B(1,3) &
          + A(2,3)*B(3,2) + A(3,2)*B(2,3)
    end

    pure function dinn42(A,B) result(C)
        ! A_lkij B_ji = rank-2 tensor
        implicit none
        real(kind=dp), intent(in) :: A(3,3,3,3), B(3,3)
        real(kind=dp)             :: C(3,3)
        C = A(:,:,1,1)*B(1,1) + A(:,:,2,2)*B(2,2) + A(:,:,3,3)*B(3,3) &
          + A(:,:,1,2)*B(2,1) + A(:,:,2,1)*B(1,2) &
          + A(:,:,1,3)*B(3,1) + A(:,:,3,1)*B(1,3) &
          + A(:,:,2,3)*B(3,2) + A(:,:,3,2)*B(2,3)
    end

    pure function dinn42_fl(A,B) result(C)
        ! A_lkij B_jl = rank-2 tensor (first and last indices of A contracted)
        implicit none
        real(kind=dp), intent(in) :: A(3,3,3,3), B(3,3)
        real(kind=dp)             :: C(3,3)
        integer                   :: ii,jj,kk
        C = 0.0d0
        do jj=1,3
            do ii=1,3
                do kk=1,3
                    C(kk,ii) = C(kk,ii) + sum(A(:,kk,ii,jj)*B(jj,:))
                end do
            end do
        end do
    end

    pure function dinn44(A,B) result(y)
        ! A_lkij B_jikl = scalar
        implicit none
        real(kind=dp), intent(in) :: A(3,3,3,3), B(3,3,3,3)
        real(kind=dp)             :: y
        integer                   :: ii,jj
        y = 0.0d0
        do jj=1,3
            do ii=1,3
                y = y + A(1,1,ii,jj)*B(jj,ii,1,1) + A(2,2,ii,jj)*B(jj,ii,2,2) + A(3,3,ii,jj)*B(jj,ii,3,3) &
                      + A(1,2,ii,jj)*B(jj,ii,2,1) + A(2,1,ii,jj)*B(jj,ii,1,2) &
                      + A(1,3,ii,jj)*B(jj,ii,3,1) + A(3,1,ii,jj)*B(jj,ii,1,3) &
                      + A(2,3,ii,jj)*B(jj,ii,3,2) + A(3,2,ii,jj)*B(jj,ii,2,3)
            end do
        end do
    end

    pure function dinn62(A,B) result(C)
        ! A_nmlkij B_ji = rank-4 tensor
        implicit none
        real(kind=dp), intent(in) :: A(3,3,3,3, 3,3), B(3,3)
        real(kind=dp)             :: C(3,3,3,3)
        C = reshape(kern_dinnX2(3**4, A,B), [3,3,3,3])
    end

    pure function dinn82(A,B) result(C)
        ! A_ponmlkij B_ji = rank-6 tensor
        implicit none
        real(kind=dp), intent(in) :: A(3,3,3,3, 3,3,3,3), B(3,3)
        real(kind=dp)             :: C(3,3,3,3, 3,3)
        C = reshape(kern_dinnX2(3**6, A,B), [3,3,3,3, 3,3])
    end

    pure function dinn84(A,B) result(C)
        ! A_ponmlkij B_jikl = rank-4 tensor
        implicit none
        real(kind=dp), intent(in) :: A(3,3,3,3, 3,3,3,3), B(3,3,3,3)
        real(kind=dp)             :: C(3,3,3,3)
        C = reshape(kern_dinnX4(3**4, A,B), [3,3,3,3])
    end

    !------------------------
    ! KERNELS (private)
    !------------------------

    ! A is any rank-N tensor passed by sequence association (no copy if contiguous):
    ! its N-2 (or N-4) leading indices are flattened into one index of length m.

    pure function kern_dinnX2(m, A,B) result(C) ! nopy
        ! C_m = A_mij B_ji
        implicit none
        integer,       intent(in) :: m
        real(kind=dp), intent(in) :: A(m,3,3), B(3,3)
        real(kind=dp)             :: C(m)
        C = A(:,1,1)*B(1,1) + A(:,2,2)*B(2,2) + A(:,3,3)*B(3,3) &
          + A(:,1,2)*B(2,1) + A(:,2,1)*B(1,2) &
          + A(:,1,3)*B(3,1) + A(:,3,1)*B(1,3) &
          + A(:,2,3)*B(3,2) + A(:,3,2)*B(2,3)
    end

    pure function kern_dinnX4(m, A,B) result(C) ! nopy
        ! C_m = A_mlkij B_jikl
        implicit none
        integer,       intent(in) :: m
        real(kind=dp), intent(in) :: A(m,3,3,3,3), B(3,3,3,3)
        real(kind=dp)             :: C(m)
        integer                   :: ii,jj
        C = 0.0d0
        do jj=1,3
            do ii=1,3
                C = C + kern_dinnX2(m, A(:,:,:,ii,jj),B(jj,ii,:,:))
            end do
        end do
    end

end module tensorprod
