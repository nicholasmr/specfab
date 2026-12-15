! N. M. Rathmann <rathmann@nbi.ku.dk> and D. A. Lilien, 2019-

! Top level fortran module of specfab

module specfab

    use constants

    use irrep
    use state
!    use reducedrep
    use moments
    use dynamics
    use memory
    use kinematics
    use viscoplastic
    use elastic
    use waveprop
    use golf

    implicit none 

contains      
           
    subroutine initspecfab()
        ! Must be called once before using dynamics module
        implicit none    
        call build_couplingtensors()
    end

end module specfab
