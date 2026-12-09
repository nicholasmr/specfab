! N. M. Rathmann <rathmann@nbi.ku.dk> and D. A. Lilien, 2019-

! eps = Strain-rate tensor (3x3)
! tau = Deviatoric stress tensor (3x3)
! A   = Flowrate factor
! n   = Flow exponent (n=1 => linear, n=inf => plastic)
! mi  = Rheological symmetry axes (m1,m2,m3)
! Ei  = Directional enhancement factors wrt. mi, Voigt-ordered: (E_xx,E_yy,E_zz,E_yz,E_xz,E_xy)

module viscoplastic

    use constants
    use tensorprod
    use irrep
    use moments

    implicit none 
    
    ! Newton solver for lambda'_i of Martin's orthotropic rheology, see lambdaprime()
    real(kind=dp), parameter, private :: lambdaprime_tol   = 1.0d-8 ! stop when E_11, E_22, E_33 are reproduced to within this relative error
    integer,       parameter, private :: lambdaprime_maxit = 50
    
    integer, parameter :: dummy_vp = 0 ! avoid f2py skip

contains      

    !---------------------------------
    ! HELPERS
    !---------------------------------
    
    pure function pexp_fwd(n) result(expo) ! nopy
        implicit none
        real(kind=dp), intent(in) :: n
        real(kind=dp) :: expo
        expo = (n-1)/2 ! power-law exponent, forward
    end
    
    pure function pexp_rev(n) result(expo) ! nopy
        implicit none
        real(kind=dp), intent(in) :: n
        real(kind=dp) :: expo
        expo = (1-n)/(2*n)  ! power-law exponent, reverse
    end
    
    function synthstress(v,w) result(tau)

        ! Synthetic stress deviator:
        !  if v parallel to w   : uniaxial compression along v
        !  if v orthogonal to w : simple shear in the v--w plane

        implicit none
        real(kind=dp), intent(in) :: v(3), w(3) ! v and w need not be unit vectors
        real(kind=dp)             :: tau(3,3)

        if (abs(dot_product(v,w)) > 0.5d0*norm2(v)*norm2(w)) then
            tau = -devdyad(v,v) ! = I/3 - v(x)v for unit v
        else
            tau = devdyad(v,w)  ! = (v(x)w + w(x)v)/2 for orthogonal unit v,w
        end if
!        tau = tau/norm2(tau) ! normalize so that tau:tau = 1
    end
    

    !---------------------------------
    ! CONSTITUTIVE EQUATIONS
    !---------------------------------


    !!!!!! ISOTROPIC RHEOLOGY !!!!!!


    function fwdrheo_iso(tau, A,n) result(eps)
    
        implicit none
        real(kind=dp), intent(in)     :: tau(3,3), A, n
        real(kind=dp)                 :: eps(3,3), fluidity
        
        fluidity = A * (dinn(tau,tau))**pexp_fwd(n)
        eps = fluidity * tau
    end

    function revrheo_iso(eps, A,n) result(tau)
    
        implicit none
        real(kind=dp), intent(in)     :: eps(3,3), A, n
        real(kind=dp)                 :: tau(3,3), viscosity
        
        viscosity = A**(-1/n) * (dinn(eps,eps))**pexp_rev(n)
        tau = viscosity * eps
    end
    
    
    !!!!!! TRANSVERSELY ISOTROPIC RHEOLOGY !!!!!!


    function fwdrheo_tiso(tau, A,n, m1,Ei) result(eps)
    
        implicit none
        real(kind=dp), intent(in) :: tau(3,3), A, n, m1(3), Ei(2)
        real(kind=dp)             :: eps(3,3), fluidity, cI,cM,cL, M(3,3), I2,I4,I5
        
        call rheoparams_tiso(Ei,n,1, cI,cM,cL)
        call rheostructs_tiso(tau,m1, M,I2,I4,I5)
        fluidity = A * (I2 + cM*I4**2 + 2*cL*I5)**pexp_fwd(n)
        eps = fluidity * (tau - cI*I4*identity + cM*I4*M + cL*anticommutator(tau,M))
    end

    function revrheo_tiso(eps, A,n, m1,Ei) result(tau)
    
        implicit none
        real(kind=dp), intent(in) :: eps(3,3), A, n, m1(3), Ei(2)
        real(kind=dp)             :: tau(3,3), viscosity, cI,cM,cL, M(3,3), J2,J4,J5
        
        call rheoparams_tiso(Ei,n,-1, cI,cM,cL)
        call rheostructs_tiso(eps,m1, M,J2,J4,J5)
        viscosity = A**(-1/n) * (J2 + cM*J4**2 + 2*cL*J5)**pexp_rev(n)
        tau = viscosity * (eps - cI*J4*identity + cM*J4*M + cL*anticommutator(eps,M))
    end

    subroutine rheoparams_tiso(Ei,n,ef, cI,cM,cL) ! nopy
    
        implicit none
        real(kind=dp), intent(in)  :: Ei(2), n ! Ei = (Emm,Emt)
        integer, intent(in)        :: ef
        real(kind=dp), intent(out) :: cI, cM, cL
        real(kind=dp)              :: ne
        integer, parameter         :: d=3
        
        ne = ef * 2/(n+1) ! ef is exponent (pre)factor
        cI = (Ei(1)**ne - 1)/(d-1)
        cM = (d*(Ei(1)**ne+1) - 2)/(d-1) - 2*Ei(2)**ne
        cL = Ei(2)**ne - 1
    end

    subroutine rheostructs_tiso(X,m1, M,I2,I4,I5) ! nopy
    
        implicit none    
        real(kind=dp), intent(in)  :: X(3,3), m1(3) ! X = eps or tau, m1 = rotational symmetry axis
        real(kind=dp), intent(out) :: M(3,3), I2, I4, I5
        
        M = outer(m1,m1)
        I2 = dinn(X,X)
        I4 = dinn(X,M)
        I5 = dinn(matmul(X,X),M)
    end


    !!!!!! TRANSVERSELY ISOTROPIC RHEOLOGY !!!!!!
    
    
    function fwdrheo_Schmid(tau, A,n, m1) result(eps)
    
        implicit none
        real(kind=dp), intent(in) :: tau(3,3), A, n, m1(3)
        real(kind=dp)             :: eps(3,3), fluidity, m4(3,3,3,3), m2(3,3), taum2(3,3), m2tau(3,3)

        m2 = outer(m1,m1)
        m4 = outer4(m1,m1,m1,m1)
        taum2 = matmul(tau,m2)
        m2tau = matmul(m2,tau)
        fluidity = A * ( dinn(matmul(tau,tau),m2) - dinn(tau,dinn42(m4,tau)) )**pexp_fwd(n)
        eps = fluidity * ( (taum2+m2tau)/2 - dinn42(m4,tau))
    end


    !!!!!! ORTHOTROPIC RHEOLOGY !!!!!!


    function fwdrheo_ortho(tau, A, n, m1,m2,m3, Ei) result(eps)

        implicit none
        real(kind=dp), intent(in) :: tau(3,3), A, n, m1(3),m2(3),m3(3), Ei(6)
        real(kind=dp)             :: eps(3,3), ci(6), Fij(6,3,3), Ii(6), fluidity

        call fwdrheoparams_ortho(Ei,n, ci)
        call rheostructs_ortho(tau,m1,m2,m3, 'F', Fij,Ii)
        fluidity = A * sum(ci*Ii**2)**pexp_fwd(n)
        eps = fluidity * sinn13(ci*Ii, Fij)
    end

    function revrheo_ortho(eps, A, n, m1,m2,m3, Ei) result(tau)

        implicit none
        real(kind=dp), intent(in) :: eps(3,3), A, n, m1(3),m2(3),m3(3), Ei(6)
        real(kind=dp)             :: tau(3,3), ci(6), Fij(6,3,3), Ii(6), viscosity

        call revrheoparams_ortho(Ei,n, ci)
        call rheostructs_ortho(eps,m1,m2,m3, 'R', Fij, Ii)
        viscosity = A**(-1/n) * sum(ci*Ii**2)**pexp_rev(n)
        tau = viscosity * sinn13(ci*Ii, Fij)
    end

    subroutine fwdrheoparams_ortho(Ei,n, ci) ! nopy
    
        implicit none
        real(kind=dp), intent(in)  :: Ei(6), n ! Ei = (E11,E22,E33,E23,E13,E12)
        real(kind=dp), intent(out) :: ci(6)
        real(kind=dp)              :: lami(6), gam
        
        call rheoparams_ortho(Ei,n, lami,gam)
        ci(1:3) = 4.0d0/3 * lami(1:3)
        ci(4:6) =       2 * lami(4:6)
    end
    
    subroutine revrheoparams_ortho(Ei,n, ci) ! nopy
    
        implicit none
        real(kind=dp), intent(in)  :: Ei(6), n ! Ei = (E11,E22,E33,E23,E13,E12)
        real(kind=dp), intent(out) :: ci(6)
        real(kind=dp)              :: lami(6), gam
        
        call rheoparams_ortho(Ei,n, lami,gam)
        ci(1:3) = 4.0d0/3 * lami(1:3)/gam
        ci(4:6) =       2 * 1/lami(4:6)
    end

    subroutine rheoparams_ortho(Ei,n, lami,gam) ! nopy
    
        implicit none
        real(kind=dp), intent(in)  :: Ei(6), n
        real(kind=dp), intent(out) :: lami(6), gam
        real(kind=dp)              :: Bij(6)
        
        Bij = Ei**(2/(n+1))
        lami(1) = -Bij(1)+Bij(2)+Bij(3)
        lami(2) = +Bij(1)-Bij(2)+Bij(3)
        lami(3) = +Bij(1)+Bij(2)-Bij(3)
        lami(4:6) = Bij(4:6)
        gam = 2*Bij(1)*Bij(2) + 2*Bij(1)*Bij(3) + 2*Bij(2)*Bij(3) - Bij(1)**2 - Bij(2)**2 - Bij(3)**2 ! = (4*A)^2 (triangle area)
    end

    subroutine rheostructs_ortho(tau, m1,m2,m3, OPT, Fij, Ii) ! nopy

        implicit none    
        real(kind=dp), intent(in)    :: tau(3,3), m1(3),m2(3),m3(3)
        character(len=1), intent(in) :: OPT
        real(kind=dp), intent(out)   :: Fij(6,3,3), Ii(6)
        real(kind=dp)                :: Mij(6,3,3)
        integer :: jj
       
        Mij = Mij_ortho(m1,m2,m3)

        if (OPT == 'F') then 
            Fij(1,:,:) = (Mij(2,:,:) - Mij(3,:,:))/2
            Fij(2,:,:) = (Mij(3,:,:) - Mij(1,:,:))/2
            Fij(3,:,:) = (Mij(1,:,:) - Mij(2,:,:))/2
        else ! OPT == 'R'
            Fij(1,:,:) = (identity - 3*Mij(1,:,:))/2
            Fij(2,:,:) = (identity - 3*Mij(2,:,:))/2
            Fij(3,:,:) = (identity - 3*Mij(3,:,:))/2
        end if 
        
        Fij(4,:,:) = sympart(Mij(4,:,:))
        Fij(5,:,:) = sympart(Mij(5,:,:))
        Fij(6,:,:) = sympart(Mij(6,:,:))

        Ii = [(dinn(tau, Fij(jj,:,:)), jj=1,6)]
    end
    
    function Mij_ortho(m1,m2,m3) result(Mij) ! nopy
    
        implicit none 
        real(kind=dp), intent(in) :: m1(3),m2(3),m3(3)
        real(kind=dp)             :: Mij(6,3,3)
        
        Mij(1,:,:) = outer(m1,m1)
        Mij(2,:,:) = outer(m2,m2)
        Mij(3,:,:) = outer(m3,m3)
        Mij(4,:,:) = outer(m2,m3)
        Mij(5,:,:) = outer(m3,m1)
        Mij(6,:,:) = outer(m1,m2)
    end


    !!!!!! Pettit's orthotropic rheology !!!!!!
    

    function fwdrheo_ortho_Pettit(tau, A, n, m1,m2,m3, Ei) result(eps)

        implicit none
        real(kind=dp), intent(in) :: tau(3,3), A, n, m1(3),m2(3),m3(3), Ei(6)
        real(kind=dp)             :: eps(3,3), ci(6), Fij(6,3,3), Ii(6), fluidity

        call fwdrheoparams_ortho(Ei, 1d0, ci) ! note n = 1 for Ei exponents
        call rheostructs_ortho(tau,m1,m2,m3, 'F', Fij,Ii)
        fluidity = A * (dinn(tau,tau))**pexp_fwd(n) ! Pettit's hypothesis: fluidity = Glen's isotropic fluidity 
        eps = fluidity * sinn13(ci*Ii, Fij)
    end

    function revrheo_ortho_Pettit(eps, A, n, m1,m2,m3, Ei) result(tau)

        implicit none
        real(kind=dp), intent(in) :: eps(3,3), A, n, m1(3),m2(3),m3(3), Ei(6)
        real(kind=dp)             :: tau(3,3), ci(6), cvi(6), Fij(6,3,3), Ii(6), viscosity, vx

        call revrheoparams_ortho(Ei, 1d0, ci)
        call rheostructs_ortho(eps,m1,m2,m3, 'R', Fij, Ii)
        cvi(1:3) = sqrt(3.0d0/2)*ci(1:3)
        cvi(4:6) = sqrt(1.0d0/2)*ci(4:6)
        vx = cvi(2)*cvi(3)*Ii(2)*Ii(3) + cvi(3)*cvi(1)*Ii(3)*Ii(1) + cvi(1)*cvi(2)*Ii(1)*Ii(2) ! extra term appearing in viscosity expression
        viscosity = A**(-1/n) * (sum(cvi**2*Ii**2) - vx)**pexp_rev(n)
        tau = viscosity * sinn13(ci*Ii, Fij)
    end


    !!!!!! Martin's orthotropic rheology !!!!!!


    function fwdrheo_ortho_Martin(tau, A, n, m1,m2,m3, Ei) result(eps)

        implicit none
        real(kind=dp), intent(in) :: tau(3,3), A, n, m1(3),m2(3),m3(3), Ei(6)
        real(kind=dp)             :: eps(3,3), lami(6), ci(6), cvi(6), gam, Fij(6,3,3), Ii(6), fluidity

        call rheoparams_ortho_Martin(Ei, n, lami, gam) 
        call rheostructs_ortho(tau,m1,m2,m3, 'F', Fij,Ii)
        
        ci(1:6) = lami(1:6)
        
        ! lambda prime, eqn. (15) in Rathmann & Lilien (2022)
        cvi(1) = 1.0d0/2 * (ci(1)**2 + ci(1)*(ci(2)+ci(3))/2 - ci(2)*ci(3)/2)
        cvi(2) = 1.0d0/2 * (ci(2)**2 + ci(2)*(ci(3)+ci(1))/2 - ci(3)*ci(1)/2)
        cvi(3) = 1.0d0/2 * (ci(3)**2 + ci(3)*(ci(1)+ci(2))/2 - ci(1)*ci(2)/2)
        cvi(4:6) = 0.5d0 * ci(4:6)**2

        fluidity = A * sum(cvi*Ii**2)**pexp_fwd(n)
        eps = fluidity * sinn13(ci*Ii, Fij)
    end

    function revrheo_ortho_Martin(eps, A, n, m1,m2,m3, Ei) result(tau)

        implicit none
        real(kind=dp), intent(in) :: eps(3,3), A, n, m1(3),m2(3),m3(3), Ei(6)
        real(kind=dp)             :: tau(3,3), lami(6), ci(6), gam, Fij(6,3,3), Ii(6), viscosity

        call rheoparams_ortho_Martin(Ei, n, lami, gam)
        call rheostructs_ortho(eps,m1,m2,m3, 'R', Fij, Ii)
        ci(1:3) = lami(1:3)/gam
        ci(4:6) = 4/lami(4:6)
        viscosity = A**(-1/n) * dinn(eps,eps)**pexp_rev(n) ! Martin's hypothesis: viscosity = Glen's isotropic viscosity
        tau = viscosity * sinn13(ci*Ii, Fij)
    end

    subroutine rheoparams_ortho_Martin(Ei, n, lami, gam) ! nopy

        implicit none
        real(kind=dp), intent(in)  :: Ei(6), n
        real(kind=dp), intent(out) :: lami(6), gam

        lami(1:3) = lambdaprime(n, [Ei(1),Ei(2),Ei(3)])
        lami(4:6) = 2 * Ei(4:6)**(1/n)
        gam = 9.0d0/16 * (lami(2)*lami(3) + lami(3)*lami(1) + lami(1)*lami(2))
    end
    
    function lambdaprime(n, Eii) result(x) ! nopy

        ! lambda'_i (i=1,2,3) of Martin's orthotropic rheology for flow exponent n and longitudinal enhancement factors Eii = (E_11,E_22,E_33).
        ! Solves F_i(x) = 0 (see lambdaprime_residual) by Newton's method with step halving.
        ! The initial guess x_i = b_j + b_k - b_i, where b_i is the solution for x_1=x_2=x_3 given E_ii alone, is exact for n=1 and for E_11=E_22=E_33.

        implicit none
        real(kind=dp), intent(in) :: n, Eii(3)
        real(kind=dp)             :: x(3), F(3), Jac(3,3), dx(3), xtry(3), Ftry(3), b(3), t
        integer                   :: it, ipiv(3), info

        b = (Eii/(2*(3.0d0/8)*(9.0d0/16)**((n-1)/2)))**(1/n)
        x = b(ji) + b(ki) - b
        call lambdaprime_residual(x, n, Eii, F, Jac)

        do it = 1, lambdaprime_maxit
            if (maxval(abs(F)/Eii) < lambdaprime_tol) return

            ! Newton step, Jac.dx = -F
            dx = -F
            call dgesv(3, 1, Jac, 3, ipiv, dx, 3, info)
            if (info /= 0) exit

            ! Halve the step until the residual decreases
            t = 1.0d0
            do
                xtry = x + t*dx
                call lambdaprime_residual(xtry, n, Eii, Ftry, Jac)
                if (norm2(Ftry/Eii) < norm2(F/Eii) .or. t < 1.0d-4) exit
                t = t/2
            end do
            x = xtry
            F = Ftry
        end do

        error stop 'specfab error: lambdaprime(): Newton iteration for lambda'' of Martin''s rheology did not converge'
    end

    subroutine lambdaprime_residual(x, n, Eii, F, Jac) ! nopy

        ! F_i(x) = f0*f1^p*(x_j+x_k)*(x_j^2+x_j*x_k+x_k^2)^p - E_ii for (i,j,k) cyclic, where f0 = 3/8, f1 = 3/16, p = (n-1)/2,
        ! and its Jacobian Jac(i,j) = dF_i/dx_j

        implicit none
        real(kind=dp), intent(in)  :: x(3), n, Eii(3)
        real(kind=dp), intent(out) :: F(3), Jac(3,3)
        real(kind=dp)              :: p, c, s, q
        integer                    :: j, k
        integer                    :: ii
        
        p = (n-1)/2
        c = 3.0d0/8 * (3.0d0/16)**p ! f0*f1^p
        Jac = 0.0d0
        do ii = 1, 3
            j = ji(ii)
            k = ki(ii)
            s = x(j) + x(k)
            q = x(j)**2 + x(j)*x(k) + x(k)**2
            F(ii)     = c * s*q**p - Eii(ii)
            Jac(ii,j) = c * (q**p + p*s*q**(p-1)*(2*x(j)+x(k)))
            Jac(ii,k) = c * (q**p + p*s*q**(p-1)*(x(j)+2*x(k)))
        end do
    end


    !---------------------------------
    ! HOMOGENIZATION
    !---------------------------------

    ! gn  : n_grain (grain powerlaw exponent)
    ! gEi : Ei_grain (grain enhancement factors)


    !!!!!! TRANSVERSELY ISOTROPIC GRAINS !!!!!!


    function fwdrheo_tiso_Sachs(tau, nlm, gEi,gn) result(eps)
    
        ! Grain-averaged forward rheology subject to Sachs homogenization (constant stress over all grains)
        
        implicit none        
        complex(kind=dp), intent(in) :: nlm(:)
        real(kind=dp), intent(in)    :: gEi(2), tau(3,3)
        integer, intent(in)          :: gn
        
        real(kind=dp) :: evc2(3,3), evc4(3,3,3,3), evc6(3,3,3,3, 3,3), evc8(3,3,3,3, 3,3,3,3) ! <c^k> terms
        real(kind=dp) :: eve0, eve2(3,3), eve4(3,3,3,3) ! <eta*c^k> terms
        real(kind=dp) :: eps(3,3), cI,cM,cL, tausq(3,3), I2, a4tau(3,3)

        call rheoparams_tiso(gEi,real(abs(gn), kind=dp),1, cI,cM,cL)
        I2 = dinn(tau,tau)

        if (gn .eq. 1) then
            eve0 = 1.0d0
            eve2 = a2(nlm)
            a4tau = mvec_to_mat(matmul(a4_Mandel(nlm),mat_to_mvec(tau))) ! = a4 : tau

        else if (gn .eq. 3) then
            if (size(nlm) < nlm_lenvec(8)) error stop "specfab error: Sachs homogenization with gn=3 requires L >= 8." ! L < 8 not allowed
            evc2 = a2(nlm)
            evc4 = a4(nlm)
            evc6 = a6(nlm)
            evc8 = a8(nlm)
            tausq = matmul(tau,tau)
            eve0 = I2* 1d0 + cM*dinn(dinn42(evc4,tau),tau) + 2*cL*dinn(evc2,tausq)
            eve2 = I2*evc2 + cM*dinn42(dinn62(evc6,tau),tau) + 2*cL*dinn42(evc4,tausq)
            eve4 = I2*evc4 + cM*dinn62(dinn82(evc8,tau),tau) + 2*cL*dinn62(evc6,tausq)
            a4tau = dinn42(eve4,tau)
            
        ! Same as gn=3 but disregarding the orientation-dependent terms in the nonlinear grain fluidity
        else if (gn .eq. -3) then 
            eve0 = I2 * 1.0d0
            eve2 = I2 * a2(nlm)
            a4tau = I2 * mvec_to_mat(matmul(a4_Mandel(nlm),mat_to_mvec(tau))) ! = I2 * a4 : tau
        else
            print *, "n_grain=", gn
            error stop "specfab error: Sachs homogenization does not support value of n_grain"
        end if

        eps = eve0*tau - cI*dinn(eve2,tau)*identity + cM*a4tau + cL*anticommutator(tau,eve2) !*(matmul(tau,eve2)+matmul(eve2,tau))
    end
    
    function fwdrheo_tiso_Taylor(tau, nlm, gEi,gn) result(eps)
        
        ! Grain-averaged forward rheology subject to Taylor homogenization (constant strain rate over all grains), supporting only gn=1.
        ! The grain-averaged reverse rheology is then linear, mvec(tau) = matmul(P, mvec(eps)), so eps follows from solving this 6x6 Mandel system.
        ! P is not symmetric because of the I(x)a2 term, so a general LU solver (dgesv) is needed rather than a Cholesky solver (dposv).
        
        implicit none        
        complex(kind=dp), intent(in) :: nlm(:)
        real(kind=dp), intent(in)    :: gEi(2), tau(3,3)
        integer, intent(in)          :: gn
        real(kind=dp)                :: eps(3,3)
        real(kind=dp)                :: cI,cM,cL, a2mat(3,3), P(6,6), PLU(6,6), x(6)
        integer                      :: ipiv(6), info
        
        if (gn /= 1) error stop 'specfab error: Taylor homogenization supports only n_grain = 1'

        call rheoparams_tiso(gEi,1.0d0,-1, cI,cM,cL) ! grain viscosity (reverse rheology) coefficients
        
        ! Grain-averaged reverse rheology in Mandel form: mvec(tau) = matmul(P, mvec(eps))
        a2mat = a2(nlm)
        P = identity6 - cI*outer(identity_vec6, mat_to_mvec(a2mat)) + cM*a4_Mandel(nlm) + cL*anticommutator_Mandel(a2mat)
        
        ! Solve P.x = mvec(tau) for x = mvec(eps); dgesv overwrites its matrix argument with the LU factors, so pass a copy of P
        x = mat_to_mvec(tau)
        PLU = P
        call dgesv(6, 1, PLU, 6, ipiv, x, 6, info)
        if (info /= 0) error stop 'specfab error: Taylor viscosity matrix inversion failed. Check that the ODF is correct (for transient problems, reducing the fabric integration time step and/or increasing regularization often helps).'
        eps = mvec_to_mat(x)
    end
  
    function fwdrheo_tSchmid_Sachs(tau, nlm, gn) result(eps)
    
        ! Grain-averaged forward TISO Schmid (tSchmid) rheology subject to Sachs homogenization (constant stress over all grains)
        
        implicit none        
        complex(kind=dp), intent(in) :: nlm(:)
        real(kind=dp), intent(in)    :: tau(3,3)
        integer, intent(in)          :: gn
        real(kind=dp)                :: eps(3,3)
        real(kind=dp)                :: a4v(6,6), a2mat(3,3), a4_tau(3,3)

        if (gn /= 1) error stop 'specfab error: Sachs homogenization of Schmid rheology supports only n_grain = 1'
        
        a4v = a4_Mandel(nlm)
        a2mat = a2(nlm)
        a4_tau = mvec_to_mat(matmul(a4v,mat_to_mvec(tau))) ! = a4 : tau 
        eps = (matmul(tau,a2mat) + matmul(a2mat,tau))/2 - a4_tau
    end

    !!! Isotropic averages 
    
    function fwdrheo_tiso_Sachs0(tau, gEi,gn) result(eps)
       
        ! Sachs average with *isotropic* ODF
       
        implicit none        
        real(kind=dp), intent(in) :: gEi(2), tau(3,3)
        integer, intent(in)       :: gn
        real(kind=dp)             :: eps(3,3), cI,cM,cL

        if (gn /= 1) error stop 'specfab error: Sachs0 homogenization supports only n_grain = 1'
        call rheoparams_tiso(gEi,real(gn, kind=dp),1, cI,cM,cL)
        eps = (1 + 2.0d0/15*cM + 2.0d0/3*cL)*tau ! n'=1            
    end
    
    function fwdrheo_tiso_Taylor0(tau, gEi,gn) result(eps)

        ! Taylor average with *isotropic* ODF

        implicit none        
        real(kind=dp), intent(in) :: gEi(2), tau(3,3)
        integer, intent(in)       :: gn
        real(kind=dp)             :: eps(3,3), cI,cM,cL

        if (gn /= 1) error stop 'specfab error: Taylor0 homogenization supports only n_grain = 1'
        call rheoparams_tiso(gEi,real(gn, kind=dp),-1, cI,cM,cL)
        eps = tau/(1 + 2.0d0/15*cM + 2.0d0/3*cL) ! Analytical inverse when isotropic
    end

    !!!!!! ORTHOTROPIC GRAINS !!!!!!


    function fwdrheo_ortho_Sachs(tau, a2_i, a4_ii, a4_jk, gEi,gn) result(eps)
    
        ! Grain-averaged forward orthotropic rheology subject to Sachs homogenization (constant stress over all grains).
        
        implicit none

        real(kind=dp), intent(in)    :: tau(3,3), gEi(6)
        real(kind=dp), intent(in)    :: a2_i(3, 3,3), a4_ii(3, 3,3,3,3), a4_jk(3, 3,3,3,3)
        integer, intent(in)          :: gn
        real(kind=dp)                :: eps(3,3), ci(6)
        real(kind=dp)                :: M2(3, 3,3,3,3), H2(3, 3,3,3,3), Q(3,3,3,3)
        integer                      :: ii
        
        if (gn /= 1) error stop 'specfab error: Sachs homogenization of orthotropic rheology supports only n_grain = 1'

        ! Tensorial coefficients
        call fwdrheoparams_ortho(gEi,real(gn, kind=dp), ci)
        
        ! Tensors
        do ii=1,3
            M2(ii, :,:,:,:) = ( a4_ii(ji(ii), :,:,:,:) + a4_ii(ki(ii), :,:,:,:) - 2*a4_sym2(a4_jk(ii, :,:,:,:)) )/4
            H2(ii, :,:,:,:) =  a4_sym4(a4_jk(ii, :,:,:,:))
        end do

        ! Linear grain fluidity    
        Q = ci(1)*M2(1,:,:,:,:) + ci(2)*M2(2,:,:,:,:) + ci(3)*M2(3,:,:,:,:) + & 
            ci(4)*H2(1,:,:,:,:) + ci(5)*H2(2,:,:,:,:) + ci(6)*H2(3,:,:,:,:) 

        eps = dinn42(Q, tau)
    end
    
    
    !---------------------------------
    ! ENHANCEMENT FACTORS
    !---------------------------------


    !!!!!! TRANSVERSELY ISOTROPIC GRAINS !!!!!!

    
    function Evw_tiso(nlm, v,w, gEi,alpha,gn) result(Evw)

        ! Enhancement factor for tran. iso. grains w/ linear-viscous Taylor--Sachs homogenization

        implicit none
        complex(kind=dp), intent(in) :: nlm(:)
        real(kind=dp), intent(in)    :: v(3),w(3), gEi(2), alpha
        integer, intent(in)          :: gn
        real(kind=dp)                :: tau(3,3), Evw
        complex(kind=dp)             :: nlm_iso(size(nlm))
        
        Evw = 0d0
        nlm_iso = 0d0
        nlm_iso(1) = nlm(1)
        tau = synthstress(v,w)
        if (alpha < 1) Evw = Evw + (1-alpha) * dinn(fwdrheo_tiso_Sachs( tau, nlm,     gEi,gn), tau) / &
                                               dinn(fwdrheo_tiso_Sachs( tau, nlm_iso, gEi,gn), tau)
        if (alpha > 0) Evw = Evw + alpha     * dinn(fwdrheo_tiso_Taylor(tau, nlm,     gEi,gn), tau) / &
                                               dinn(fwdrheo_tiso_Taylor(tau, nlm_iso, gEi,gn), tau)
    end
    
    function Ei_tiso(nlm, e1,e2,e3, gEi,alpha,gn) result (Ei)

        ! Enhancement factors wrt. ei.
        ! These are the eigenenhancements if ei = fabric symmetry axes (typically a2 eigenvectors).

        implicit none
        complex(kind=dp), intent(in) :: nlm(:)
        real(kind=dp), intent(in)    :: e1(3),e2(3),e3(3), gEi(2), alpha
        integer, intent(in)          :: gn
        real(kind=dp)                :: Ei(6), e(3,3)
        integer                      :: kk
        
        e = reshape([e1,e2,e3],[3,3]) ! e(j,i)
        do kk = 1,6
            Ei(kk) = Evw_tiso(nlm, e(:,vi(kk)), e(:,wi(kk)), gEi,alpha,gn)
        end do
    end
    
    function Ei_tiso_arr(nlm, e1,e2,e3, gEi,alpha,gn) result (Ei)
        implicit none
        complex(kind=dp), intent(in) :: nlm(:,:)
        real(kind=dp), intent(in)    :: e1(size(nlm,1),3), e2(size(nlm,1),3), e3(size(nlm,1),3), gEi(2), alpha
        integer, intent(in)          :: gn
        real(kind=dp)                :: Ei(size(nlm,1),6)
        integer                      :: kk
        
        do kk = 1,size(nlm,1)
            Ei(kk,:) = Ei_tiso(nlm(kk,:), e1(kk,:),e2(kk,:),e3(kk,:), gEi,alpha,gn)
        end do
    end
    
    
    !!!!!! SCHMID GRAINS !!!!!!
    
    
    function Evw_tSchmid(nlm, v,w, gn) result(Evw)

        implicit none
        complex(kind=dp), intent(in) :: nlm(:)
        real(kind=dp), intent(in)    :: v(3),w(3)
        integer, intent(in)          :: gn
        real(kind=dp)                :: tau(3,3), Evw
        complex(kind=dp)             :: nlm_iso(size(nlm))

        nlm_iso = 0d0
        nlm_iso(1) = nlm(1)
        tau = synthstress(v,w)
        Evw = dinn(fwdrheo_tSchmid_Sachs(tau, nlm,     gn), tau) / &
              dinn(fwdrheo_tSchmid_Sachs(tau, nlm_iso, gn), tau)
    end

    function Ei_tSchmid(nlm, e1,e2,e3, gn) result (Ei)

        implicit none
        complex(kind=dp), intent(in) :: nlm(:)
        real(kind=dp), intent(in)    :: e1(3), e2(3), e3(3)
        integer, intent(in)          :: gn
        real(kind=dp)                :: Ei(6), e(3,3)
        integer                      :: kk

        e = reshape([e1,e2,e3],[3,3]) ! e(j,i)
        do kk = 1,6
            Ei(kk) = Evw_tSchmid(nlm, e(:,vi(kk)), e(:,wi(kk)), gn)
        end do
    end
    
    
    !!!!!! OTHER !!!!!!
    

    function E_CAFFE(nlm, tau, Emin, Emax, gn)  result(E)
    
        ! CAFFE enhancement factor

        implicit none

        complex(kind=dp), intent(in)  :: nlm(:)
        real(kind=dp), intent(in)     :: tau(3,3), Emin, Emax
        integer, intent(in)           :: gn 
        integer                       :: n_RSS 
        real(kind=dp)                 :: E, D, gam, Dmaxpow
        real(kind=dp), parameter      :: Dmax(4) = (/ 0d0, 5/2d0, 0d0, 35/8d0 /) ! for n_RSS = [1,2,3,4]

        E = 0.0d0 ! init

        if (gn .eq. 1) then
            ! assume linear grain rheology that depends on RSS^2 (gn=1)
            n_RSS = 2 
            D = ev_deformability(nlm, tau) ! <D>
!        else if (gn .eq. 3) then
!            ! gn=3 nonlinear grain rheology depends on RSS^4
!            ! TODO
!            n_RSS = 4 
!            D = 0d0
!            D = ev_deformability4(nlm, tau)
        else
            error stop 'specfab error: RSS exponent of Schmid model in CAFFE not valid.'
        end if
        
        Dmaxpow = Dmax(n_RSS)**(4.0d0/n_RSS) ! e.g. (5/2)**2 for n_RSS=2 (regular CAFFE model)
    
        if (D .lt. 1) then
            gam = (4.0d0/n_RSS)/(Dmaxpow-1) * (Emax-1)/(1-Emin) ! <D> exponent for range 0 <= <D> <= 1  
            E = Emin + (1-Emin)*D**gam
        else
            E = ((Emax-1)*D**(4.0d0/n_RSS) + Dmaxpow - Emax)/(Dmaxpow-1)
        end if
    end
    
    function E_CAFFE_arr(nlm, tau, Emin, Emax, gn)  result(E)
        implicit none
        complex(kind=dp), intent(in) :: nlm(:,:)
        real(kind=dp), intent(in)    :: tau(size(nlm,1),3,3), Emin, Emax
        integer, intent(in)          :: gn 
        real(kind=dp)                :: E(size(nlm,1))
        integer                      :: ii
        E = 0.0d0 ! init
        do ii = 1,size(nlm,1)
            E(ii) = E_CAFFE(nlm(ii,:), tau(ii,:,:), Emin, Emax, gn)
        end do 
    end

    function Ei_DECAF(nlm, e1,e2,e3, Emin,Emax, gn) result (Ei)

        ! Directional CAFFE (DECAF)

        implicit none
        complex(kind=dp), intent(in) :: nlm(:)
        real(kind=dp), intent(in)    :: e1(3), e2(3), e3(3), Emin, Emax
        integer, intent(in)          :: gn
        real(kind=dp)                :: Ei(6), e(3,3), tau(3,3)
        integer                      :: kk
        
        e = reshape([e1,e2,e3],[3,3]) ! e(j,i)
        do kk = 1,6
            tau = synthstress(e(:,vi(kk)), e(:,wi(kk)))
            Ei(kk) = E_CAFFE(nlm, tau, Emin, Emax, gn)
        end do
    end

    function Ei_DECAF_arr(nlm, e1,e2,e3, Emin,Emax, gn) result (Ei)
        implicit none
        complex(kind=dp), intent(in) :: nlm(:,:)
        real(kind=dp), intent(in)    :: e1(size(nlm,1),3), e2(size(nlm,1),3), e3(size(nlm,1),3), Emin, Emax
        integer, intent(in)          :: gn
        real(kind=dp)                :: Ei(size(nlm,1),6)
        integer                      :: nn
        do nn = 1,size(nlm,1)
            Ei(nn,:) = Ei_DECAF(nlm(nn,:), e1(nn,:),e2(nn,:),e3(nn,:), Emin,Emax, gn)
        end do
    end

    function E_EIE(eps, nglen, nlm, m1,m2,m3, gEi,alpha,gn)  result(E)
    
        ! Equivalent Isotropic Enhancement (EIE)

        implicit none
        complex(kind=dp), intent(in) :: nlm(:)
        real(kind=dp), intent(in)    :: eps(3,3), nglen, m1(3),m2(3),m3(3), gEi(2), alpha
        integer, intent(in)          :: gn
        real(kind=dp)                :: E, epsE_iso, epsE_ort, Ei(6), q
        real(kind=dp)                :: ci(6), Fij(6,3,3), Ii(6)

        ! Effective orthotropic strain rate
        Ei = Ei_tiso(nlm, m1,m2,m3, gEi,alpha,gn)
        call revrheoparams_ortho(Ei,nglen, ci)
        call rheostructs_ortho(eps,m1,m2,m3, 'R', Fij, Ii)
        epsE_ort = sqrt(sum(ci*Ii**2)/2) 

        ! Effective isotropic strain rate
        epsE_iso = sqrt(dinn(eps,eps)/2)
        
        ! Definition of EIE
        q = -nglen-1
        E = (epsE_ort/epsE_iso)**q
    end


    !!!!!! ORTHOTROPIC GRAINS !!!!!!

    
    function Evw_ortho(qlm_1,qlm_2,qlm_3, v,w, gEi,alpha,gn)  result(Evw)

        ! Orthotropic version of Evw_tiso, but only for gn=1 Sachs homogenization

        implicit none        
        complex(kind=dp), intent(in) :: qlm_1(:), qlm_2(:), qlm_3(:) ! distributions of of slip-system axes qi = (b,n,v), respectively
        real(kind=dp), intent(in)    :: v(3),w(3), gEi(6), alpha ! gEi = (Ebb, Enn, Evv, Env, Ebv, Enb)
        integer, intent(in)          :: gn
        real(kind=dp)                :: tau(3,3), Evw
        complex(kind=dp)             :: qlm_iso(size(qlm_1))
        real(kind=dp)                :: a2_i(3, 3,3),     a4_ii(3, 3,3,3,3),     a4_jk(3, 3,3,3,3) 
        real(kind=dp)                :: a2_i_iso(3, 3,3), a4_ii_iso(3, 3,3,3,3), a4_jk_iso(3, 3,3,3,3) 

        qlm_iso(:) = 0.0d0
        qlm_iso(1) = qlm_1(1)
        
        call ai_ortho(qlm_1,   qlm_2,   qlm_3,   a2_i,     a4_ii,     a4_jk)
        call ai_ortho(qlm_iso, qlm_iso, qlm_iso, a2_i_iso, a4_ii_iso, a4_jk_iso)

        tau = synthstress(v,w)
        ! alpha is unused as long as this is just the Sachs homogenization, but may change in the future
        Evw = dinn(fwdrheo_ortho_Sachs(tau, a2_i,     a4_ii,     a4_jk,     gEi,gn), tau) / &
              dinn(fwdrheo_ortho_Sachs(tau, a2_i_iso, a4_ii_iso, a4_jk_iso, gEi,gn), tau)
    end
    
    function Ei_ortho(qlm_1,qlm_2,qlm_3, e1,e2,e3, gEi,alpha,gn)  result(Ei)

        implicit none
        complex(kind=dp), intent(in) :: qlm_1(:), qlm_2(:), qlm_3(:) ! distributions of of slip-system axes qi = (b,n,v), respectively
        real(kind=dp), intent(in)    :: e1(3) ,e2(3), e3(3), gEi(6), alpha ! gEi = (Ebb, Enn, Evv, Env, Ebv, Enb)
        integer, intent(in)          :: gn
        real(kind=dp)                :: Ei(6), e(3,3)
        integer                      :: kk
        
        e = reshape([e1,e2,e3],[3,3]) ! e(j,i)
        do kk = 1,6
            Ei(kk) = Evw_ortho(qlm_1,qlm_2,qlm_3, e(:,vi(kk)), e(:,wi(kk)), gEi,alpha,gn)
        end do
    end
    
    function Ei_ortho_arr(qlm_1,qlm_2,qlm_3, e1,e2,e3, gEi,alpha,gn) result (Ei)

        implicit none
        complex(kind=dp), intent(in) :: qlm_1(:,:), qlm_2(:,:), qlm_3(:,:) ! distributions of of slip-system axes qi = (b,n,v), respectively
        real(kind=dp), intent(in)    :: e1(size(qlm_1,1),3), e2(size(qlm_1,1),3), e3(size(qlm_1,1),3), gEi(6), alpha ! gEi = (Ebb, Enn, Evv, Env, Ebv, Enb)
        integer, intent(in)          :: gn
        real(kind=dp)                :: Ei(size(qlm_1,1),6)
        integer                      :: kk
        
        do kk = 1,size(qlm_1,1)
            Ei(kk,:) = Ei_ortho(qlm_1(kk,:), qlm_2(kk,:), qlm_3(kk,:), e1(kk,:),e2(kk,:),e3(kk,:), gEi,alpha,gn)
        end do
    end
    
    !!! DISCRETE VERSIONS !!!
    
    ! "vorti" is used instead of "vi" for vorticity axes, since "vi" is the Voigt index list
    
    function Evw_ortho_discrete(bi,ni,vorti, v,w, gEi,alpha,gn)  result(Evw)

        implicit none
        real(kind=dp), intent(in) :: bi(:,:), ni(:,:), vorti(:,:) ! dim=(grain no, xyz)
        real(kind=dp), intent(in) :: v(:,:), w(:,:), gEi(6), alpha
        integer, intent(in)       :: gn
        real(kind=dp)             :: tau(3,3), Evw(size(v,2))
        integer                   :: nn, ii
        
        real(kind=dp) :: mi(3,3,size(bi,1)) ! m'_i, xyz, grain no (different index ordering compared to inputs bi,ni,vorti)
        real(kind=dp) :: a2_i(3, 3,3),     a4_ii(3, 3,3,3,3),     a4_jk(3, 3,3,3,3) 
        real(kind=dp) :: a2_i_iso(3, 3,3), a4_ii_iso(3, 3,3,3,3), a4_jk_iso(3, 3,3,3,3) 
    
        mi(1,:,:) = transpose(bi)
        mi(2,:,:) = transpose(ni)
        mi(3,:,:) = transpose(vorti)
        call ai_ortho_discrete(mi, a2_i, a4_ii, a4_jk)

        ! Exact isotropic moments, for normalization consistent with the (exact) discrete moments
        do ii = 1,3
            a2_i_iso(ii,:,:)      = a2_iso
            a4_ii_iso(ii,:,:,:,:) = a4_iso
            a4_jk_iso(ii,:,:,:,:) = a4_joint_iso
        end do
    
        ! Loop over stress configurations for which enhancement factors are requested
        do nn = 1,size(v,2)
            tau = synthstress(v(:,nn),w(:,nn))
            Evw(nn) = dinn(fwdrheo_ortho_Sachs(tau, a2_i,     a4_ii,     a4_jk,     gEi,gn), tau) / &
                      dinn(fwdrheo_ortho_Sachs(tau, a2_i_iso, a4_ii_iso, a4_jk_iso, gEi,gn), tau)
        end do
    end
    
    function Ei_ortho_discrete(bi,ni,vorti, e1,e2,e3, gEi,alpha,gn)  result(Ei)

        implicit none
        real(kind=dp), intent(in) :: bi(:,:), ni(:,:), vorti(:,:) ! dim=(grain no, xyz)
        real(kind=dp), intent(in) :: e1(3), e2(3), e3(3), gEi(6), alpha ! gEi = (Ebb, Enn, Evv, Env, Ebv, Enb)
        integer, intent(in)       :: gn
        real(kind=dp)             :: v(3,6),w(3,6), e(3,3)
        real(kind=dp)             :: Ei(6)
        integer                   :: ii
        
        e = reshape([e1,e2,e3],[3,3]) ! e(j,i)
        do ii = 1,6
            v(:,ii) = e(:,vi(ii))
            w(:,ii) = e(:,wi(ii))
        end do
        Ei = Evw_ortho_discrete(bi,ni,vorti, v,w, gEi,alpha,gn) 
    end
    
    function Ei_ortho_discrete_arr(bi,ni,vorti, e1,e2,e3, gEi,alpha,gn)  result(Ei)

        implicit none
        real(kind=dp), intent(in) :: bi(:,:,:), ni(:,:,:), vorti(:,:,:) ! dim=(tstep, grain no, xyz)
        real(kind=dp), intent(in) :: e1(size(bi,1),3), e2(size(bi,1),3), e3(size(bi,1),3)
        real(kind=dp), intent(in) :: gEi(6), alpha ! gEi = (Ebb, Enn, Evv, Env, Ebv, Enb)
        integer, intent(in)       :: gn
        integer                   :: nn
        real(kind=dp)             :: Ei(size(bi,1),6)

        do nn = 1,size(bi,1)
            Ei(nn,:) = Ei_ortho_discrete(bi(nn,:,:),ni(nn,:,:),vorti(nn,:,:), e1(nn,:),e2(nn,:),e3(nn,:), gEi,alpha,gn)
        end do
    end
    
end module viscoplastic
