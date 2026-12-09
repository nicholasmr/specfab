! N. M. Rathmann <rathmann@nbi.ku.dk>, 2022-

module elastic

    use constants
    use tensorprod
    use moments

    implicit none 
    
    integer, parameter :: dummy_elastic = 0 ! avoid f2py skip

contains      

    !---------------------------------
    ! CONSTITUTIVE EQUATIONS
    !---------------------------------
    
    !!! Transversely isotropic !!!

    function revelas_tiso(strain, lam,mu, Elam,Emu,Egam,m) result(stress)

        implicit none
        real(kind=dp), intent(in) :: strain(3,3), lam,mu, Elam,Emu,Egam,m(3)
        real(kind=dp)             :: stress(3,3)
        real(kind=dp)             :: mm(3,3),L(3,3), J1,J4
        real(kind=dp)             :: k1,k2,k3,k4,k5

        call revelasparams_tiso(lam,mu,Elam,Emu,Egam, k1,k2,k3,k4,k5)                
        call elasstructs_tiso(strain,m, mm,L,J1,J4)
        stress = k1*J1*identity + k2*strain + k3*(J4*identity + J1*mm) + k4*J4*mm + k5*L
    end

    function fwdelas_tiso(stress, lam,mu, Elam,Emu,Egam,m) result(strain)

        implicit none
        real(kind=dp), intent(in) :: stress(3,3), lam,mu, Elam,Emu,Egam,m(3)
        real(kind=dp)             :: strain(3,3)
        real(kind=dp)             :: mm(3,3),L(3,3), I1,I4
        real(kind=dp)             :: k1,k2,k3,k4,k5
        
        call fwdelasparams_tiso(lam,mu,Elam,Emu,Egam, k1,k2,k3,k4,k5)
        call elasstructs_tiso(stress,m, mm,L,I1,I4)
        strain = k1*I1*identity + k2*stress + k3*(I4*identity + I1*mm) + k4*I4*mm + k5*L 
    end

    subroutine elasstructs_tiso(X,m, mm,L,I1,I4) ! nopy

        implicit none
        real(kind=dp), intent(in)  :: X(3,3), m(3)
        real(kind=dp), intent(out) :: mm(3,3),L(3,3), I1,I4

        mm = outer(m,m)
        L  = anticommutator(X,mm) ! matmul(X,mm) + matmul(mm,X)
        I1 = X(1,1) + X(2,2) + X(3,3)
        I4 = dinn(X,mm)
    end
    
    subroutine revelasparams_tiso(lam,mu,Elam,Emu,Egam, k1,k2,k3,k4,k5) ! nopy

        implicit none
        real(kind=dp), intent(in)  :: lam,mu, Elam,Emu,Egam
        real(kind=dp), intent(out) :: k1,k2,k3,k4,k5
        real(kind=dp)              :: gam
        
        gam = lam + 2*mu ! Isotropic P-wave modulus (gamma)

        k1 = lam
        k2 = 2*mu
        k3 = - lam*(1-Elam)
        k4 = ((1+Egam)*gam - 2*(Elam*lam + 2*Emu*mu))
        k5 = - 2*mu*(1-Emu)
    end
    
    subroutine fwdelasparams_tiso(lam,mu,Elam,Emu,Egam, k1,k2,k3,k4,k5) ! nopy

        implicit none
        real(kind=dp), intent(in)  :: lam,mu, Elam,Emu,Egam
        real(kind=dp), intent(out) :: k1,k2,k3,k4,k5
        real(kind=dp)              :: gam, xi

        gam = lam + 2*mu ! Isotropic P-wave modulus
        xi = 2*Egam*gam*(lam+mu) - 2*(Elam*lam)**2

        k1 = ((Elam*lam)**2 - Egam*gam*lam)/(2*mu*xi)
        k2 = 1/(2*mu)
        k3 = (Egam*gam*lam - Elam*lam*(Elam*lam + 2*mu))/(2*mu*xi)
        k4 = (4*mu*lam*(1+Elam) + 4*mu**2 + Egam*gam**2 - Elam**2*lam**2)/(2*mu*xi) - 1/(Emu*mu)
        k5 = (1-Emu)/(2*Emu*mu)
    end

    !!! Aux routines !!!
    
    subroutine Cij_to_Lame_tiso(Cij, Lame)

        implicit none
        real(kind=dp), intent(in)  :: Cij(5)  ! C11,C33,C55,C12,C13
        real(kind=dp), intent(out) :: Lame(5) ! lam,mu, Elam,Emu,Egam
        real(kind=dp)              :: C66

        C66 = (Cij(1)-Cij(4))/2
        Lame(1) = Cij(4)
        Lame(2) = C66
        Lame(3) = Cij(5)/Cij(4)
        Lame(4) = Cij(3)/C66
        Lame(5) = Cij(2)/Cij(1)
    end
    
    subroutine Cij_to_Lame_ortho(Cij, Lame)

        implicit none
        real(kind=dp), intent(in)  :: Cij(9)  ! C11,C22,C33,C44,C55,C66, C23,C13,C12
        real(kind=dp), intent(out) :: Lame(9) ! lam11,lam22,lam33, lam23,lam13,lam12, mu1,mu2,mu3

        Lame(7) = Cij(5)+Cij(6)-Cij(4) ! mu1
        Lame(8) = Cij(4)+Cij(6)-Cij(5) ! mu2
        Lame(9) = Cij(4)+Cij(5)-Cij(6) ! mu3
        
        Lame(1) = Cij(1)-2*Lame(7)
        Lame(2) = Cij(2)-2*Lame(8)
        Lame(3) = Cij(3)-2*Lame(9)
        
        Lame(4) = Cij(7)
        Lame(5) = Cij(8)
        Lame(6) = Cij(9)
    end
    
    subroutine Lame_olivine_A2X(LameA, Xtype, LameX)
        implicit none
        real(kind=dp), intent(in)  :: LameA(9) ! (lam11,lam22,lam33, lam23,lam13,lam12, mu1,mu2,mu3) w.r.t. m1',m2',m3'
        real(kind=dp), intent(out) :: LameX(9)
        character*1, intent(in) :: Xtype
        
        if (Xtype == 'B') then
            LameX(:) = [LameA(3),LameA(2),LameA(1), LameA(6),LameA(5),LameA(4), LameA(9),LameA(8),LameA(7)] ! (b,n,v)=(m3',m2',m1')
        else if (Xtype == 'C') then
            LameX(:) = [LameA(3),LameA(1),LameA(2), LameA(6),LameA(4),LameA(5), LameA(9),LameA(7),LameA(8)] ! (b,n,v)=(m3',m2',m1')
        else
            stop "Lame_olivine_A2X(): Fabric type not supported"
        end if        
    end
    
    !---------------------------------
    ! HOMOGENIZATION
    !---------------------------------
    
    !!! Transversely isotropic !!!
    
    function revelas_tiso_Reuss(strain, nlm, lam,mu, Elam,Emu,Egam) result(stress)

        ! Reuss-averaged elastic constitutive equation assuming transversely isotropic grains: sig(<eps>) 
        
        implicit none
        
        complex(kind=dp), intent(in) :: nlm(:)
        real(kind=dp), intent(in)    :: strain(3,3)
        real(kind=dp), intent(in)    :: lam,mu, Elam,Emu,Egam ! monocrystal parameters
        real(kind=dp)                :: stress(3,3) ! sigma

        real(kind=dp) :: k1,k2,k3,k4,k5 ! aux params
        real(kind=dp) :: a2mat(3,3), a2v(6), a4v(6,6)
        real(kind=dp) :: P(6,6), L(6,6), strain_vec(6,1) !,  P_reg(6,6),strain_vec_reg(6,1)
        integer       :: info

        call fwdelasparams_tiso(lam,mu,Elam,Emu,Egam, k1,k2,k3,k4,k5)
        
!        call f_ev_ck_Mandel(nlm, a2v, a4v) ! Structure tensors in Mandel notation: a2v = ev_c2_Mandel, B = ev_c4_Mandel
        a2v = a2_Mandel(nlm)
        a4v = a4_Mandel(nlm)
        a2mat = mvec_to_mat(a2v) ! = a2
        L = anticommutator_Mandel(a2mat)
        
        ! Matrix "P" of the vectorized bulk Reuss rheology: strain = matmul(P, stress)
        P = k1*outer(identity_vec6,identity_vec6) + k2*identity6 &
            + k3*(outer(identity_vec6,a2v) + outer(a2v,identity_vec6)) + k4*a4v + k5*L 

        ! Solve *inverse* problem; we are seeking stress given strain in strain = matmul(P, stress).
        strain_vec(:,1) = mat_to_mvec(strain)
        call dposv('L', 6, 1, P, 6, strain_vec, 6, info) ! strain_vec is now "stress_vec" solution. For some reason, "U" does not work.

        ! Ill posed? => Regularization needed.
        if (info /= 0) then
!            P_reg          = matmul(TRANSPOSE(P),P) + 1e-6*identity6
!            strain_vec_reg = matmul(TRANSPOSE(P),strain_vec)
!            call dposv('L', 6, 1, P_reg, 6, strain_vec_reg, 6, info)
!            strain_vec = strain_vec_reg
!            if (info /= 0) then
                stop 'specfab error: Reuss elasticity-matrix inversion failed! Please check the ODF (nlm) is correct.'
!            end if
        end if
        
        ! Revert solution to 3x3
        stress = mvec_to_mat(strain_vec)
    end
   
end module elastic
