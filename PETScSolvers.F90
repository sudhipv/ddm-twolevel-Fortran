!! This MODULE is a part of HPSFEM package : Ajit Desai : Dec 2015
!! This is the common MODULE contains various subrountines for PETSc
!! This is mainly written to make use of PETSc for solving FEM or DDM problems
!! If you want to include any other PETSc Solvers, then this is the place
!! Contains: Deterministic Solvers
!! 1. PETSCc_direct   : Direct DDM Solver using PETSc
!! 2. PETSc_detlpcgm  : One-Level Lumped-PCGM Solver using PETSc
!! 3. PETSc_detlpcgm  : Two-Level NNC-PCGM Solver using PETSc
!! 4. PETSc_coarsepcgm: Lumped-PCGM for Coarse Problem using PETSc
!! 5. PETScSolverPreAssembled : Solver for pre-assembled Amat, fvec using ksp
!!-----------------------------------------------------------------------------------

MODULE PETScSolvers

use common
use myCommon
use PETScommon

IMPLICIT NONE


CONTAINS


!!***************************************************************************************
!! The Preconditioned Conjugate Gradient Method (PCGM) : Using PETSc-KSP-Solver
!! With Two Level Neumann-Neumann Preconditioner : Neumann-Neumann with Coarse Grid
!! Algorithm:5 from the report

SUBROUTINE PETSc_detnncpcgm(pid,p,e,t,np,ne,nt,nb,nbg,nri,nci,nbgc,amp,dbounds,const_diff,Ui,Ub,Ub_g,maxiter,tol)

#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>
#include <petsc/finclude/petscmat.h>
#include <petsc/finclude/petscksp.h>
#include <petsc/finclude/petscpc.h>

!! PETSc-Variables Definition
    Vec              PetVeci,PetVecir,PetVecc,PetVecb,PetVecr
    Vec              SolVeci,SolVecir,SolVecc,SolVecb,SolVecr  !!Remove PQb and test
    Vec              PFi,PFg,PPb,PetVecc2
    Mat              PAii,PAgg,PAig,PAgi
    Mat              PAir,PAri,PArc,PAcr
    Mat              PAmat,PAcc,PAic,PAci
    PetscInt         ni,nir
    PetscScalar      NegOne

    KSP              kspAi,kspAm,kspAc
    PC               pcAi,pcAm,pcAc

!! Fortan-Variable Definitions
    integer :: pid,nb,np,nbg,ierr,i,j,nci,nri,nbgc,ne,nt,maxiter

    double precision :: Ui((np-nb)*1),Ub(nb*1),Ub_g(nbg*1)
    double precision :: rho_next,rho_curr, alpha, beta, err, tol
    double precision :: Gi(nb*1),RGi(nbg*1),yb(nb*1),ybc((np-nci)*1)

    double precision :: rb(nb*1),Pb(nb*1),Qb(nb*1),RZb(nbg*1),RQb(nbg*1)
    double precision :: rb_g(nbg*1),Pb_g(nbg*1),Qb_g(nbg*1),Zb_g(nbg*1)

    double precision :: Dmat(nb*1,nb*1), RcSmat(nci*1,nb*1)
    double precision :: RrSmat(nri*1,nb*1), BcSmat(nci*1,nbgc*1)
    double precision :: BcSmatT(nbgc*1,nci*1),FrS(nri*1), FcS(nci*1)
    double precision :: RcSmatT(nb*1,nci*1), RrSmatT(nb*1,nri*1)

    double precision :: v1(nri*1), DcBc(nbgc*1), dcS(nci*1)
    double precision :: Dc(nbgc*1), Zc(nbgc*1), ZcS(nci*1)
    double precision :: v2(nri*1), ZrS(nri*1), Zr2(nb*1)
    double precision :: Zc2(nb*1), Zs(nb*1), ZsD(nb*1)
    double precision :: out12((np-nci)*1), DcR(nci*1)   !!Remove DcR and test
    double precision :: tolc = 1.0d-4

    integer, dimension(np-nb) :: tempi
    integer, dimension(nb)    :: tempb
    integer, dimension(np-nci):: tempir
    integer, dimension(nci)   :: tempc
    integer, dimension(nri)   :: tempr


    double precision                     :: amp, const_diff
    integer, dimension(3,ne)             :: e
    integer, dimension(3,nt)             :: t
    double precision, dimension(2,np)    :: p
    double precision, dimension(2,2)     :: dbounds

!!!-------------------------------------------------------------------------------------------
!! PETSc-Initialize
    call PetscInitialize(PETSC_NULL_CHARACTER,ierr)

    !! Initiate Array's
    Ub_g(:)  = 0.0d0
    rho_next = 0.0d0
    rho_curr = 0.0d0
    NegOne   = -1.0

    ni=np-nb           !! Number of interior nodes
    nir=np-nci         !! Number of int+rema nodes

!!!---------------------------------------------------------------------------------------
    if (pid .eq. 0) print*, '------------------------------------------------'
    if (pid .eq. 0) print*, 'Initializing Deterministic-Two-Level-NNC-PCGM...'
    if (pid .eq. 0) print*, '------------------------------------------------'


!!!-------------------------------------------------------------------------------------------
!! Assemble Subdomain-Level Matrices directly as PETSc Matrices
    call GetMatSeqOneLevel(PAii, PAgg, PAig, PAgi, p, e, t, np, ne, nt, nb, dbounds, const_diff, ierr)
    call GetMatSeqTwoLevel(PAmat, PAcc, PAic, PAci, PAir, PAri, PArc, PAcr, p, e, t, &
                           np, ne, nt, nb, nci, dbounds, const_diff, ierr)

    call GetVecSeqTwoLevel(PFi,PFg,SolVeci,SolVecb,tempi,tempb,p,e,t,np,ne,nt,nb,nci,amp,dbounds,ierr)

    call GetVecSeqTemp2(nir,PetVecir,Solvecir,tempir,ierr)
    call GetVecSeqTemp2(nri,PetVecr,Solvecr,tempr,ierr)
    call GetVecSeqTemp2(nci,PetVecc,Solvecc,tempc,ierr)
    call GetVecSeqTemp1(nci,PetVecc2,ierr)
    call GetVecSeqTemp1(nb,PetVecb,ierr)
    call GetVecSeqTemp1(ni,PetVeci,ierr)
    call GetVecSeqTemp1(nb,PPb,ierr)


!!!-------------------------------------------------------------------------------------------
    if (pid .eq. 0) print*, '---------------------------------------------------------------'
    if (pid .eq. 0) print*, 'Using Sparse-Iterative-PETSc-KSP Solver For Interior Problem...'
    if (pid .eq. 0) print*, '---------------------------------------------------------------'


    !! Step 3 : Solve
    !call PETScKSP(ksp,pc,PAii,PFi,SolVeci,ierr)
    call PETSc_KSP(kspAi,pcAi,PAii,PFi,SolVeci,ierr)

    !! Step 4 : Compute
    call MatMult(PAgi,SolVeci,SolVecb,ierr)       !! A(1) x(2) = b(3)
    call VecAYPX(SolVecb,NegOne,PFg,ierr);        !! (y,a,x):y = x + a*y
    call VecGetValues(SolVecb, nb, tempb, Gi, ierr)

    !! Step 5 : Gather
    call getubg(pid,nb,nbg,1,RGi,Gi)
    CALL MPI_ALLREDUCE(RGi,rb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)

!!-----------------------------------------------------------------------------------------------
!! Two-Level Newmann-Newmann Precondtioner: AD
!! Step 6 : Preconditioning : Using : Algorithm 7 from the report
    !! Sub-Step 3 : Scatter
    call getub(pid,nb,nbg,1,rb_g,rb)

    !! Sub-Step 4 : Weighting
    call getBDM(pid, nb, Dmat)
    call multiply(Dmat,rb,yb,nb*1,nb*1,1)

    !! Sub-Step 5 & 6 : Compute
    call getRrS(pid, nb, nri, RrSmat)
    call multiply(RrSmat,yb,FrS,nri*1,nb*1,1)   !FrS = matmul(RrSmat,yb)
    call getRcS(pid, nb, nci, RcSmat)
    call multiply(RcSmat,yb,FcS,nci*1,nb*1,1)   !FcS = matmul(RcSmat,yb)

!!-----------------------------------------------------------------------------------------------
    !! Sub-Step 7 : Solve
    ybc(:) = 0.0d0
    ybc(((np-nb)*1+1):(np-nci)*1) = FrS

    call SetVecSeq(nir,ybc,PetVecir,ierr)
    call PETSc_KSP(kspAm,pcAm,PAmat,PetVecir,SolVecir,ierr)
    call VecGetValues(SolVecir, nir, tempir, out12, ierr)

    v1 = out12(((np-nb)*1+1):(np-nci)*1)

!!!------------------- Section3/Parallel MatrixVector Product ---------------------!!!
!!! Scr*v1 = [Acr - (Aci *inv(Aii)*Air)]*v1
    !! Sub-Step 8 : Compute
    !call GetVecSeq(nri,v1,PetVecr,SolVecr,tempr,ierr)
    call SetVecSeq(nri,v1,PetVecr,ierr)
    call MatMult(PAir,PetVecr,PetVeci,ierr)

    call KSPSolve(kspAi,PetVeci,SolVeci,ierr)
    !call VecGetValues(SolVeci, ni, tempi, u12, ierr)

    call MatMult(PAci,SolVeci,SolVecc,ierr)
    call MatMult(PAcr,PetVecr,PetVecc,ierr)
    call VecAXPY(PetVecc,NegOne,SolVecc,ierr);        !! (y,a,x): y = x + a*y
    call VecGetValues(PetVecc, nci, tempc, dcS, ierr)

    !! Sub-Step 9 : Update
    dcS = FcS - dcS

    !! Sub-Step 10 : Gather
    call getBcS(pid, nci, nbgc, BcSmat)
    BcSmatT = TRANSPOSE(BcSmat)
    call multiply(BcSmatT,dcS,DcBc,nbgc*1,nci*1,1)
    CALL MPI_ALLREDUCE(DcBc,Dc,nbgc*1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
    !!CALL MPI_REDUCE(DcBc,Dc,nbgc*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

!!-----------------------------------------------------------------------------------------------
!! Sub-Step 12 : Coarse Problem: LUMPED-PCGM : Algorithm 9 from the report : Fcc Zc = Dc
!!-----------------------------------------------------------------------------------------------

    call SetPETScKSP(kspAc,pcAc,PAcc,ierr)

    call PETSc_coarsepcgm(pid,nb,np,nci,nri,nbg,nbgc,1,BcSmat,BcSmatT,&
               kspAi,pcAi,kspAm,pcAm,kspAc,pcAc,PetVeci,PetVecir,PetVecc,PetVecr,&
               SolVeci,SolVecir,SolVecc,SolVecr,PetVecc2,tempi,tempr,tempc,tempir,&
               PAcc,PAic,PAir,PAci,PAri,PArc,PAcr,Dc,Zc,tolc)

!!-----------------------------------------------------------------------------------------------
    !! Sub-Step 14 : Scatter
    CALL MPI_BCAST(Zc,nbgc*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call multiply(BcSmat,Zc,ZcS,nci*1,nbgc*1,1)           !! ZcS = matmul(BcSmat,Zc)

!!!-------------------Section1/Parallel MatrixVector Product ---------------------!!!
!!! Src*ZcS = [Arc - (Ari *inv(Aii)*Air)]*ZcS
    !! Sub-Step 15 : Compute
    call SetVecSeq(nci,ZcS,PetVecc,ierr)
    call MatMult(PAic,PetVecc,PetVeci,ierr)

    call KSPSolve(kspAi,PetVeci,SolVeci,ierr)
    call MatMult(PAri,SolVeci,SolVecr,ierr)
    call MatMult(PArc,PetVecc,PetVecr,ierr)
    call VecAXPY(PetVecr,NegOne,SolVecr,ierr)
    call VecGetValues(PetVecr, nri, tempr, v2, ierr)

    !! Sub-Step 16 : Update
    v2 = FrS - v2

!!-----------------------------------------------------------------------------------------------
!!! Solving Naumann-Naumann Problem: solve(nri*1,1,Srr,ZrS,v2)
!!-----------------------------------------------------------------------------------------------
    !! Sub-Step 17 : Solve
    ybc(((np-nb)*1+1):(np-nci)*1) = v2
    call SetVecSeq(nir,ybc,PetVecir,ierr)
    call KSPSolve(kspAm,PetVecir,SolVecir,ierr)
    call VecGetValues(SolVecir, nir, tempir, out12, ierr)

    ZrS = out12(((np-nb)*1+1):(np-nci)*1)

!!-----------------------------------------------------------------------------------------------
    !! Sub-Step 18 & 19 : Compute
    RcSmatT = TRANSPOSE(RcSmat)
    RrSmatT = TRANSPOSE(RrSmat)
    call multiply(RrSmatT,ZrS,Zr2,nb*1,nri*1,1)
    call multiply(RcSmatT,ZcS,Zc2,nb*1,nci*1,1)

    !! Sub-Step 20 : Update
    Zs = Zr2 + Zc2

    !! Sub-Step 21 : Weighting
    ZsD = matmul(Dmat,Zs)

    !! Sub-Step 22 : Gather
    call getubg(pid,nb,nbg,1,RZb,ZsD)
    CALL MPI_REDUCE(RZb,Zb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

!!-----------------------------------------------------------------------------------------------
    !! Step 8 : Compute
    if (pid .eq. 0) Pb_g = Zb_g
    if (pid .eq. 0) rho_next = dot_product(rb_g,Zb_g)

!!-----------------------------------------------------------------------------------------------
    !! Step 10 : For loop : Main Coarse iterations
    do i = 1,maxiter

        !! Step 12 : Scatter
        CALL MPI_BCAST(Pb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        call getub(pid,nb,nbg,1,Pb_g,Pb)

        !! Step 13 : Solve
        call SetVecSeq(nb,Pb,PPb,ierr)
        call MatMult(PAig,PPb,PetVeci,ierr)
        call KSPSolve(kspAi,PetVeci,SolVeci,ierr)

        !! Step 14 : Compute ***** CHECK FOR ERROR in using out2 instead of outb : Feb 1, 2016 *****
        call MatMult(PAgi,SolVeci,SolVecb,ierr)
        call MatMult(PAgg,PPb,PetVecb,ierr)
        call VecAXPY(PetVecb,NegOne,SolVecb,ierr)
        call VecGetValues(PetVecb, nb, tempb, Qb, ierr)

        !! Step 15 : Gather
        call getubg(pid,nb,nbg,1,RQb,Qb)
        CALL MPI_REDUCE(RQb,Qb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

!!-----------------------------------------------------------------------------------------------
        !! Step 16, 17, 18 & 19 : Compute & Update
        if (pid .eq. 0) then
            rho_curr = rho_next
            alpha = rho_curr/dot_product(Qb_g,Pb_g)
            err = alpha*alpha*dot_product(Pb_g,Pb_g)/dot_product(Ub_g,Ub_g)
            Ub_g = Ub_g + alpha*Pb_g
            rb_g = rb_g - alpha*Qb_g

            !! Step 20 : Exit
            print*, '----------------'
            print*, 'Main Iteration #',i, ', relative error of ',err
            print*, '----------------'
            !!print*, 'and sum of Ub of ', sum(Ub_g)
        end if

        CALL MPI_BCAST(err,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        if (err .lt. tol) exit

!!-----------------------------------------------------------------------------------------------
!! Two-Level Newmann-Newmann Precondtioner: AD
        !! Step 21 : Preconditioning : Using : Algorithm 7 from the report
        !! Sub-Step 3 : Scatter
        CALL MPI_BCAST(rb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        call getub(pid,nb,nbg,1,rb_g,rb)                  ! -> rb

        !! Sub-Step 4 : Weighting
        call multiply(Dmat,rb,yb,nb*1,nb*1,1)       ! yb = matmul(Dmat,rb)

        !! Sub-Step 5 & 6 : Compute
        call multiply(RrSmat,yb,FrS,nri*1,nb*1,1)   !FrS = matmul(RrSmat,yb) !
        call multiply(RcSmat,yb,FcS,nci*1,nb*1,1)   !FcS = matmul(RcSmat,yb)

!!-----------------------------------------------------------------------------------------------
        !!call solve(nri*1,1,Srr,v1,FrS)                    ! -> v1
        !! Sub-Step 7 : Solve
        ybc(((np-nb)*1+1):(np-nci)*1) = FrS
        call SetVecSeq(nir,ybc,PetVecir,ierr)
        call KSPSolve(kspAm,PetVecir,SolVecir,ierr)
        call VecGetValues(SolVecir, nir, tempir, out12, ierr)

        v1 = out12(((np-nb)*1+1):(np-nci)*1)

!!!------------------- Section3/Parallel MatrixVector Product ---------------------!!!
!!! Scr*v1 = [Acr - (Aci *inv(Aii)*Air)]*v1
        !! Sub-Step 8 : Compute
        call SetVecSeq(nri,v1,PetVecr,ierr)
        call MatMult(PAir,PetVecr,PetVeci,ierr)
        call KSPSolve(kspAi,PetVeci,SolVeci,ierr)

        call MatMult(PAci,SolVeci,SolVecc,ierr)
        call MatMult(PAcr,PetVecr,PetVecc,ierr)
        call VecAXPY(PetVecc,NegOne,SolVecc,ierr)        !! y = x + a*y
        call VecGetValues(PetVecc, nci, tempc, dcS, ierr)

        !! Sub-Step 9 : Update
        dcS = FcS - dcS

        !! Sub-Step 10 : Gather
        call multiply(BcSmatT,dcS,DcBc,nbgc*1,nci*1,1)    !! to make Ro = 0 use DcBc(:) = 0.0d0
        CALL MPI_ALLREDUCE(DcBc,Dc,nbgc*1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)

!!-----------------------------------------------------------------------------------------------
!! Sub-Step 12 : Coarse Problem: LUMPED-PCGM : Algorithm 9 from the report
!!-----------------------------------------------------------------------------------------------
        call PETSc_coarsepcgm(pid,nb,np,nci,nri,nbg,nbgc,1,BcSmat,BcSmatT,&
                   kspAi,pcAi,kspAm,pcAm,kspAc,pcAc,PetVeci,PetVecir,PetVecc,PetVecr,&
                   SolVeci,SolVecir,SolVecc,SolVecr,PetVecc2,tempi,tempr,tempc,tempir,&
                   PAcc,PAic,PAir,PAci,PAri,PArc,PAcr,Dc,Zc,tolc)

!!-----------------------------------------------------------------------------------------------
        !! Sub-Step 14 : Scatter
        CALL MPI_BCAST(Zc,nbgc*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        call multiply(BcSmat,Zc,ZcS,nci*1,nbgc*1,1)           !! ZcS = matmul(BcSmat,Zc)

!!!-------------------Section1/Parallel MatrixVector Product ---------------------!!!
!!! Src*ZcS = [Arc - (Ari *inv(Aii)*Air)]*ZcS
        !! Sub-Step 15 : Compute
        call SetVecSeq(nci,ZcS,PetVecc,ierr)
        call MatMult(PAic,PetVecc,PetVeci,ierr)

        call KSPSolve(kspAi,PetVeci,SolVeci,ierr)

        call MatMult(PAri,SolVeci,SolVecr,ierr)
        call MatMult(PArc,PetVecc,PetVecr,ierr)
        call VecAXPY(PetVecr,NegOne,SolVecr,ierr)
        call VecGetValues(PetVecr, nri, tempr, v2, ierr)

        !! Sub-Step 16 : Update
        v2 = FrS - v2

!!-----------------------------------------------------------------------------------------------
!!-----------------------------------------------------------------------------------------------
        !! Sub-Step 17 : Solve
        ybc(((np-nb)*1+1):(np-nci)*1) = v2
        call SetVecSeq(nir,ybc,PetVecir,ierr)
        call KSPSolve(kspAm,PetVecir,SolVecir,ierr)
        call VecGetValues(SolVecir, nir, tempir, out12, ierr)

        ZrS = out12(((np-nb)*1+1):(np-nci)*1)

!!-----------------------------------------------------------------------------------------------
        !! Sub-Step 18 & 19 : Compute
        call multiply(RrSmatT,ZrS,Zr2,nb*1,nri*1,1)
        call multiply(RcSmatT,ZcS,Zc2,nb*1,nci*1,1)

        !! Sub-Step 20 : Update
        Zs = Zr2 + Zc2

        !! Sub-Step 21 : Weighting
        ZsD = matmul(Dmat,Zs)                      !! call multiply(Dmat,Zs,ZsD,nb*1,nb*1,1)

        !! Sub-Step : Gather
        call getubg(pid,nb,nbg,1,RZb,ZsD)
        CALL MPI_REDUCE(RZb,Zb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
        !! Preconditioning Ends Here

!!-----------------------------------------------------------------------------------------------
        !! Step 22, 23 & 24 : Compute & Update
        if (pid .eq. 0) then
            rho_next = dot_product(rb_g,Zb_g)
            beta = rho_next/rho_curr
            Pb_g = Zb_g + beta*Pb_g
        end if

    end do
    !! Main PCGM -iterations ends here
    !! Output : Global interface solution vector

!!-----------------------------------------------------------------------------------------------
!!!-----------------------------------------------------------------------------------------------
    !! Step 28 : Scatter
    CALL MPI_BCAST(Ub_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call getub(pid,nb,nbg,1,Ub_g,Ub)

    !! Step 29 : Compute & Solve
    call SetVecSeq(nb,Ub,PetVecb,ierr)
    call MatMult(PAig,PetVecb,PetVeci,ierr)     !! A(1) x(2) = b(3)

    !Ui = Fi-out2
    call VecAYPX(PetVeci,NegOne,PFi,ierr)       !! (y,a,x): y=x+a*y
    call KSPSolve(kspAi,PetVeci,SolVeci,ierr)
    call VecGetValues(SolVeci, ni, tempi, Ui, ierr)
    !! Output : Local interface & interior solution vectors


!!!----------------------------------------------------------------
!!! PETSc-Destroy & Finalize
    call VecDestroy(PetVeci,ierr)
    call VecDestroy(PetVecir,ierr)
    call VecDestroy(PetVecc,ierr)
    call VecDestroy(PetVecb,ierr)
    call VecDestroy(PetVecr,ierr)
    call VecDestroy(SolVeci,ierr)
    call VecDestroy(SolVecir,ierr)
    call VecDestroy(SolVecc,ierr)
    call VecDestroy(SolVecb,ierr)
    call VecDestroy(SolVecr,ierr)
    call VecDestroy(PetVecc2,ierr)
    call VecDestroy(PFi,ierr)
    call VecDestroy(PFg,ierr)
    call VecDestroy(PPb,ierr)
    !call VecDestroy(PQb,ierr)
    Call MatDestroy(PAii,ierr)
    Call MatDestroy(PAig,ierr)
    Call MatDestroy(PAgi,ierr)
    Call MatDestroy(PAgg,ierr)
    Call MatDestroy(PAcc,ierr)
    Call MatDestroy(PAic,ierr)
    Call MatDestroy(PAci,ierr)
    Call MatDestroy(PAcr,ierr)
    Call MatDestroy(PArc,ierr)
    Call MatDestroy(PAir,ierr)
    Call MatDestroy(PAri,ierr)
    Call MatDestroy(PAmat,ierr)
    Call KspDestroy(kspAi,ierr)
    Call KspDestroy(kspAm,ierr)
    Call KspDestroy(kspAc,ierr)

call PetscFinalize(ierr)

END SUBROUTINE PETSc_detnncpcgm
!!!-----------------------------------------------------------------------------------------------

!!***************************************************************************************
!! Coarse Problem: Lumped-PCGM Solver

SUBROUTINE PETSc_coarsepcgm(pid,nb,np,nci,nri,nbg,nbgc,npceout,BcSmat,BcSmatT,&
            kspAi,pcAi,kspAm,pcAm,kspAc,pcAc,PetVeci,PetVecir,PetVecc,PetVecr,&
            SolVeci,SolVecir,SolVecc,SolVecr,PetVecc2,tempi,tempr,tempc,tempir,&
            PAcc,PAic,PAir,PAci,PAri,PArc,PAcr,Dc,Zc,tolc)

#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>
#include <petsc/finclude/petscmat.h>
#include <petsc/finclude/petscksp.h>
#include <petsc/finclude/petscpc.h>


!! PETSc-Variables Definition
    Vec              PetVecc,SolVecc,PetVeci,SolVeci,PetVecc2
    Vec              PetVecr,SolVecr,PetVecir,SolVecir
    Mat              PAcc,PAic,PAci,PAir
    Mat              PAri,PArc,PAcr
    PetscInt         ni,nir
    PetscScalar      NegOne

    KSP              kspAi,kspAm,kspAc
    PC               pcAi,pcAm,pcAc

!! Fortran-Variables Definition
    integer, dimension(np-nb)            :: tempi
    integer, dimension(nri)              :: tempr
    integer, dimension(nci)              :: tempc
    integer, dimension(np-nci)           :: tempir

    integer :: maxiter = 100
    integer :: pid,nb,np,nbg,ierr,j,npceout,nci,nri,nbgc
    double precision :: tolc

    double precision :: Dc(nbgc*npceout), Zc(nbgc*npceout)
    double precision :: BcSmat(nci*npceout,nbgc*npceout), BcSmatT(nbgc*npceout,nci*npceout)

    double precision :: DcR1(nri*npceout),DcR2(nri*npceout),u22((np-nci)*npceout)
    double precision :: DcR3(nci*npceout),DcR4(nci*npceout)
    double precision :: Pb_gc(nbgc*npceout),out3c((np-nci)*npceout)
    double precision :: RZbc(nbgc*npceout), DcR(nci*npceout),out13(nci*npceout),Zb_gc(nbgc*npceout)
    double precision :: Qbr(nci*npceout),RQbc(nbgc*npceout),Qb_gc(nbgc*npceout)
    double precision :: rho_nextc,rho_currc, alphac, betac, errc


!!----------------------------------------------------------------------------------------
    rho_nextc = 0.0d0
    rho_currc = 0.0d0
    ni = np-nb
    nir = np-nci
    NegOne = -1.0

!!----------------------------------------------------------------------------------------
!!STEP 2 : Preconditioning
!if (pid .eq. 0) print*, 'PCGM for CourseProblem...'
    !!STEP 3 : Scatter
    call multiply(BcSmat,Dc,DcR,nci*npceout,nbgc*npceout,1)

    !!STEP 4 : Solve
    call SetVecSeq(nci,DcR,PetVecc,ierr)
    call KSPSolve(kspAc,PetVecc,SolVecc,ierr)
    call VecGetValues(SolVecc, nci, tempc, out13, ierr)

    !!STEP 5 : Gather
    call multiply(BcSmatT,out13,RZbc,nbgc*npceout,nci*npceout,1)
    CALL MPI_REDUCE(RZbc,Zb_gc,nbgc*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

    !!STEP 7 & 8 : Compute
    if (pid .eq. 0) Pb_gc = Zb_gc
    if (pid .eq. 0) rho_nextc = dot_product(Dc,Zb_gc)

!!--------------------------------------------------------------------------------------------
    !!STEP 9 : Main Iteration
    Zc(:) = 0.0d0
    do j = 1,maxiter

        !!STEP 11 : Scatter
        CALL MPI_BCAST(Pb_gc,nbgc*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        call multiply(BcSmat,Pb_gc,DcR,nci*npceout,nbgc*npceout,1)

!!!-------------------Section1/Parallel MatrixVector Product ---------------------!!!
!!! Src*v1 = [Arc - (Ari *inv(Aii)*Aic)]*DcR
        !!STEP 12 : Compute
        call SetVecSeq(nci,DcR,PetVecc,ierr)
        call MatMult(PAic,PetVecc,PetVeci,ierr)
        call KSPSolve(kspAi,PetVeci,SolVeci,ierr)
        call MatMult(PAri,SolVeci,SolVecr,ierr)
        call MatMult(PArc,PetVecc,PetVecr,ierr)

        !DcR1 = u14 - u13
        call VecAXPY(PetVecr,NegOne,SolVecr,ierr);
        call VecGetValues(PetVecr, nri, tempr, DcR1, ierr)

!!!-------------------Section2/Parallel MatrixVector Product---------------------!!!
!!! inv(Srr)*DcR1
        !!STEP 13 : Solve
        u22(:) = 0.0d0
        u22(((np-nb)*npceout+1):(np-nci)*npceout)=DcR1
        call SetVecSeq(nir,u22,PetVecir,ierr)
        call KSPSolve(kspAm,PetVecir,SolVecir,ierr)
        call VecGetValues(SolVecir, nir, tempir, out3c, ierr)

        DcR2 = out3c(((np-nb)*npceout+1):(np-nci)*npceout)

!!!-------------------Section3/Parallel MatrixVector Product ---------------------!!!
!!! Scr*DcR2 = [Acr - (Aci *inv(Aii)*Air)]*DcR2
        !!STEP 14 : Compute
        call SetVecSeq(nri,DcR2,PetVecr,ierr)
        call MatMult(PAir,PetVecr,PetVeci,ierr)
        call KSPSolve(kspAi,PetVeci,SolVeci,ierr)
        call MatMult(PAci,SolVeci,SolVecc,ierr)
        call MatMult(PAcr,PetVecr,PetVecc,ierr)

        !DcR3 = u24 - u23
        call VecAXPY(PetVecc,NegOne,SolVecc,ierr)
        call VecGetValues(PetVecc, nci, tempc, DcR3, ierr)


!!!-------------------Section4/Parallel MatrixVector Product ---------------------!!!
!!! Scc*DcR = [Acc - (Aci *inv(Aii)*Aic)]*DcR
        !!STEP 15 : Compute
        call SetVecSeq(nci,DcR,PetVecc,ierr)
        call MatMult(PAic,PetVecc,PetVeci,ierr)
        call KSPSolve(kspAi,PetVeci,SolVeci,ierr)
        call MatMult(PAci,SolVeci,SolVecc,ierr)
        call MatMult(PAcc,PetVecc,PetVecc2,ierr)

        !DcR4 = u24 - u23
        call VecAXPY(PetVecc2,NegOne,SolVecc,ierr);
        call VecGetValues(PetVecc2, nci, tempc, DcR4, ierr)

!!-------------------------------------------------------------------------------------------------
        !!STEP 16 : Update
        Qbr = DcR4 - DcR3
        !!STEP 17 : Gather
        call multiply(BcSmatT,Qbr,RQbc,nbgc*npceout,nci*npceout,1)
        CALL MPI_REDUCE(RQbc,Qb_gc,nbgc*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

        !!STEP 19 to 22 : Compute & Update
        if (pid .eq. 0) then
            rho_currc = rho_nextc
            alphac = rho_currc/dot_product(Qb_gc,Pb_gc)
            errc = alphac*alphac*dot_product(Pb_gc,Pb_gc)/dot_product(Zc,Zc)
            Zc = Zc + alphac*Pb_gc
            Dc = Dc - alphac*Qb_gc
            !print*, 'iteration # ',j,'relative error of', errc
        end if

        !!STEP 23 : Exit
        CALL MPI_BCAST(errc,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        if (errc .lt. tolc) exit

!!-------------------------------------------------------------------------------------------------
    !!STEP 24: Preconditioing
        !!STEP 25 : Scatter
        CALL MPI_BCAST(Dc,nbgc*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        call multiply(BcSmat,Dc,DcR,nci*npceout,nbgc*npceout,1)

        !!STEP 26 : Solve
        call SetVecSeq(nci,DcR,PetVecc,ierr)
        call KSPSolve(kspAc,PetVecc,SolVecc,ierr)
        call VecGetValues(SolVecc, nci, tempc, out13, ierr)

        !!STEP 27 : Gather
        call multiply(BcSmatT,out13,RZbc,nbgc*npceout,nci*npceout,1)
        CALL MPI_REDUCE(RZbc,Zb_gc,nbgc*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

!!-------------------------------------------------------------------------------------------------
        !!STEP 29 to 31 : Compute & Update
        if (pid .eq. 0) then
            rho_nextc = dot_product(Dc,Zb_gc)
            betac = rho_nextc/rho_currc
            Pb_gc = Zb_gc + betac*Pb_gc
        end if
    end do

!! if (pid .eq. 0) print*, 'iteration # ',j,'relative error of', errc
!! STEP 32 : Iteration End

END SUBROUTINE PETSc_coarsepcgm
!!!----------------------------------------------------------------------------------------------



!!!!***************************************************************************************
!!!! PCGM : With Lumped Preconditioner : Using PETSc-KSP-Solver :: Algorithm:2 from the report
!
!SUBROUTINE PETSc_detlpcgm(pid,p,e,t,np,ne,nt,nb,nbg,amp,dbounds,const_diff,Ui,Ub,Ub_g,maxiter,tol)
!
!#include <petsc/finclude/petscsys.h>
!#include <petsc/finclude/petscvec.h>
!#include <petsc/finclude/petscmat.h>
!#include <petsc/finclude/petscksp.h>
!#include <petsc/finclude/petscpc.h>
!
!!! PETSc-Variables Definition
!    Mat              PAii,PAgg,PAig,PAgi
!    Vec              PFi, PFg, PPb, PQb
!    Vec              PetVeci, SolVeci
!    Vec              PetVecb, SolVecb
!    KSP              ksp
!    PC               pc
!
!!! Fortran-Variables Definition
!    double precision :: rho_next, rho_curr, alpha, beta, err
!    double precision :: Ui((np-nb)*1), Ub(nb*1), Ub_g(nbg*1)
!    double precision :: Gi(nb*1), RGi(nbg*1), Zb(nb*1), Pb(nb*1)
!    double precision :: rb(nb*1), Qb(nb*1), RZb(nbg*1), RQb(nbg*1)
!    double precision :: Zb_g(nbg*1),Pb_g(nbg*1), rb_g(nbg*1), Qb_g(nbg*1)
!    double precision :: amp, const_diff, tol, NegOne
!
!    integer                              :: maxiter,ierr,i
!    integer(kind=8)                      :: pid,np,ne,nt,nb,nbg,ni
!    integer(kind=8), dimension(np-nb)    :: tempi
!    integer(kind=8), dimension(nb)       :: tempb
!    integer, dimension(nb)       :: tempb2
!    integer, dimension(np-nb)    :: tempi2
!    integer, dimension(3,ne)             :: e
!    integer, dimension(3,nt)             :: t
!    double precision, dimension(2,np)    :: p
!    double precision, dimension(2,2)     :: dbounds
!    integer(kind=8), parameter           :: npceout = 1
!!!!----------------------------------------------------------------
!!! PETSc-Initialize
!    call PetscInitialize(PETSC_NULL_CHARACTER,ierr)
!
!    NegOne   =-1.0d0
!    Ub_g(:)  = 0.0d0
!    rho_next = 0.0d0
!    rho_curr = 0.0d0
!    ni=np-nb
!    !!!---------------------------------------------------------------------------------------
!    if (pid .eq. 0) print*, '---------------------------------------------------'
!    if (pid .eq. 0) print*, 'Initializing Deterministic-One-Level-Lumped-PCGM...'
!    if (pid .eq. 0) print*, '---------------------------------------------------'
!
!!!!-------------------------------------------------------------------------------------------
!!! Assemble Subdomain-Level Matrices directly as PETSc Matrices
!    call GetMatSeqOneLevel(PAii,PAgg,PAig,PAgi, p, e, t, np,ne, nt, nb, dbounds, const_diff, ierr)
!    call GetVecSeqOneLevel(PFi,PFg,SolVeci,SolVecb,tempi,tempb,p,e,t,np,ne,nt,nb,amp,dbounds,ierr)
!
!    !!!-------------------------------------------------------------------------------------------
!    if (pid .eq. 0) print*, '---------------------------------------------------------------'
!    if (pid .eq. 0) print*, 'Using Sparse-Iterative-PETSc-KSP Solver For Interior Problem...'
!    if (pid .eq. 0) print*, '---------------------------------------------------------------'
!
!    !!!-------------------------------------------------------------------------------------------
!    !! Parallel-Preconditioning effect
!    !! Step 3 : Solve
!    call PETScKSP(ksp,pc,PAii,PFi,SolVeci,ierr)
!
!
!    !! Step 4 : Compute
!    call MatMult(PAgi,SolVeci,SolVecb,ierr)           !! A(1) x(2) = b(3)
!    call VecAYPX(SolVecb,NegOne,PFg,ierr);            !! y = x + a*y
!    tempb2 = INT(tempb)
!    call VecGetValues(SolVecb, nb, tempb2, Gi, ierr)   !! Solvecb => Gi
!
!    !! Step 5 : Gather
!    call getubg(pid,nb,nbg,npceout,RGi,Gi)
!    CALL MPI_REDUCE(RGi,rb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!    !! Step 6 : Scatter
!    CALL MPI_BCAST(rb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!    call getub(pid,nb,nbg,npceout,rb_g,rb)
!
!    !! Step 7 : Solve
!    !call GetVecSeq(nb,rb,Prb,PZb,tempb,ierr)
!    call GetVecSeq(nb,rb,PetVecb,SolVecb,tempb,ierr)
!    call PETScKSP(ksp,pc,PAgg,PetVecb,SolVecb,ierr)
!    tempb2 = INT(tempb)
!    call VecGetValues(SolVecb, nb, tempb2, Zb, ierr)
!
!    !! Step 8 : Gather
!    call getubg(pid,nb,nbg,npceout,RZb,Zb)
!    CALL MPI_REDUCE(RZb,Zb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!    !! Step 10 & 11 : Compute
!    if (pid .eq. 0) Pb_g = Zb_g
!    if (pid .eq. 0) rho_next = dot_product(rb_g,Zb_g)
!
!!!!-------------------------------------------------------------------------------------------
!    !! Step 12 : Main For Loop for each iteration
!    do i = 1,maxiter
!
!        !! Parallel Matrix-Vector product
!        !! Step 14 : Scatter
!        CALL MPI_BCAST(Pb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!        call getub(pid,nb,nbg,npceout,Pb_g,Pb)
!
!        !! Step 15 : Solve
!        !call multiply(Aig,Pb,out2,(np-nb)*1,nb*1,1)
!        call GetVecSeq(nb,Pb,PPb,SolVecb,tempb,ierr)
!        call GetVecSeqDummy(ni,PetVeci,tempi,ierr)
!        call MatMult(PAig,PPb,PetVeci,ierr)
!        call PETScKSP(ksp,pc,PAii,PetVeci,SolVeci,ierr)
!
!        !! Step 16 : Compute
!        call MatMult(PAgi,SolVeci,SolVecb,ierr)
!        call GetVecSeqDummy(nb,PQb,tempb,ierr)
!        call MatMult(PAgg,PPb,PQb,ierr)
!        call VecAXPY(PQb,NegOne,SolVecb,ierr)
!        tempb2 = INT(tempb)
!        call VecGetValues(PQb, nb, tempb2, Qb, ierr)
!
!        !! Step 17 : Gather
!        call getubg(pid,nb,nbg,npceout,RQb,Qb)
!        CALL MPI_REDUCE(RQb,Qb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!        !!!-------------------------------------------------------------------------------------------
!        !! Step 18, 19, 20 & 21 : Compute & Update
!        if (pid .eq. 0) then
!            rho_curr = rho_next
!            alpha = rho_curr/dot_product(Qb_g,Pb_g)
!            err = alpha*alpha*dot_product(Pb_g,Pb_g)/dot_product(Ub_g,Ub_g)
!            Ub_g = Ub_g + alpha*Pb_g
!            rb_g = rb_g - alpha*Qb_g
!            print*, 'iteration # ', i, ', relative error of ', err
!            !!print*, 'and sum of Ub of ', sum(Ub_g)
!        end if
!
!        !! Step 22 : Exit
!        CALL MPI_BCAST(err,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!        if (err .lt. tol) exit
!
!        !!!-------------------------------------------------------------------------------------------
!        !! Parallel-Preconditioning effect
!        !! Step 23 : Scatter
!        CALL MPI_BCAST(rb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!        call getub(pid,nb,nbg,npceout,rb_g,rb)
!
!        !! Step 24 : Solve
!        call GetVecSeq(nb,rb,PetVecb,SolVecb,tempb,ierr)
!        call PETScKSP(ksp,pc,PAgg,PetVecb,SolVecb,ierr)
!        tempb2 = INT(tempb)
!        call VecGetValues(SolVecb, nb, tempb2, Zb, ierr)
!
!        !! Step 25 : Gather
!        call getubg(pid,nb,nbg,npceout,RZb,Zb)
!        CALL MPI_REDUCE(RZb,Zb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!        !! Step 26, 27 & 28 : Compute & Update
!        if (pid .eq. 0) then
!        rho_next = dot_product(rb_g,Zb_g)
!        beta = rho_next/rho_curr
!        Pb_g = Zb_g + beta*Pb_g
!        end if
!    end do
!!! Step 32 : Output : Global interface solution vector
!
!    !!!-------------------------------------------------------------------------------------------
!    !! Step 33 : Scatter
!    CALL MPI_BCAST(Ub_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!    call getub(pid,nb,nbg,npceout,Ub_g,Ub)
!
!    !! Step 34 : Solve
!    call GetVecSeq(nb,Ub,PetVecb,SolVecb,tempb,ierr)
!    call MatMult(PAig,PetVecb,PetVeci,ierr)
!    call VecAXPY(PFi,NegOne,PetVeci,ierr)
!    call PETScKSP(ksp,pc,PAii,PFi,SolVeci,ierr)
!    tempi2 = INT(tempi)
!    call VecGetValues(SolVeci, ni, tempi2, Ui, ierr)
!!! Step 36 : Output : Local interface & interior solution vectors
!
!    !!!----------------------------------------------------------------
!    !!! PETSc-Finalize
!    call VecDestroy(PQb,ierr)
!    call VecDestroy(PPb,ierr)
!    call VecDestroy(PFg,ierr)
!    call VecDestroy(PFi,ierr)
!    call VecDestroy(PetVeci,ierr)
!    call VecDestroy(SolVeci,ierr)
!    call VecDestroy(PetVecb,ierr)
!    call VecDestroy(SolVecb,ierr)
!    Call MatDestroy(PAgg,ierr)
!    Call MatDestroy(PAii,ierr)
!    Call MatDestroy(PAgi,ierr)
!    Call MatDestroy(PAig,ierr)
!    Call KspDestroy(ksp,ierr)
!
!call PetscFinalize(ierr)
!
!
!END SUBROUTINE PETSc_detlpcgm



!!!***************************************************************************************
!!! The Direct Sub-structuring Method Using PETSc-KSP-Solver
!!! Algorithm:1 from the report
!SUBROUTINE PETSCc_direct(pid,Aii,Aig,Agi,Agg,Fi,Fg, np, nb,nbg, ne, nt, amp, dbounds, meanc,Ui,Ub,Ub_g)
!
!#include <petsc/finclude/petscsys.h>
!#include <petsc/finclude/petscvec.h>
!#include <petsc/finclude/petscmat.h>
!#include <petsc/finclude/petscksp.h>
!#include <petsc/finclude/petscpc.h>
!
!    Vec              PetVec,SolVec,PetcalG,SolvecUb_g
!    Mat              PetMat,PetS
!    KSP              ksp
!    PC               pc
!
!    PetscInt         rank,size
!    PetscBool        flg
!    PetscReal        tol
!    PetscInt         n,m
!
!    double precision, dimension(np-nb)   :: temp2
!    integer, dimension(np-nb)            :: tempi
!    integer, dimension(nbg)              :: tempbg
!
!    integer :: np, ne, nt
!    double precision :: amp, meanc
!    integer, dimension(3,ne) :: eg
!    integer, dimension(3,nt) :: tg
!    double precision, dimension(2,np) :: pg
!    double precision, dimension(2,2) :: dbounds
!
!
!    integer :: pid, nb, nbg, ierr
!    double precision :: Aii((np-nb),(np-nb)),Aig((np-nb),nb)
!    double precision :: Agi(nb,(np-nb)),Agg(nb,nb)
!    double precision :: Fi((np-nb)),Fg(nb),Fii(np-nb)
!    double precision :: Si(nb*1,nb*1), Gi(nb*1), Rmat(nb*1,nbg*1)
!    double precision :: RSiR(nbg*1,nbg*1),S(nbg*1,nbg*1),RGi(nbg*1)
!
!    double precision :: out1((np-nb)*1,nb*1),out2((np-nb)*1)
!    double precision :: Ub_g(nbg*1),calG(nbg*1),Ui((np-nb)*1),Ub(nb*1)
!
!
!!!!----------------------------------------------------------------
!!! PETSc-Initialize
!    call PetscInitialize(PETSC_NULL_CHARACTER,ierr)
!
!!!!-------------------------------------------------------------------------------------------
!!! Step 3: Solve
!    if (pid .eq. 0) print*, '----------------------------------------------'
!    if (pid .eq. 0) print*, 'Initializing PETSc-Deterministic-Direct-DDM...'
!    if (pid .eq. 0) print*, '----------------------------------------------'
!
!    if (pid .eq. 0) print*, 'solving once using : Lapack-Dense-Solver ' 
!    call solve((np-nb)*1,nb*1,Aii,out1,Aig)
!
!!! Step 4: Compute
!    Si = Agg - matmul(Agi,out1)
!
!!! Step 5: Solve
!    if (pid .eq. 0) print*, 'solving twice using : PETSc-Sparse-Solver '
!    !!call solve((np-nb)*1,1,Aii,out2,Fi)
!        n = np-nb
!        call GetVecSeq(n,Fi,PetVec,Solvec,tempi,ierr)
!        call GetMatSeq(n,n,Aii,PetMat,ierr)
!        call PETScKSP(ksp,pc,PetMat,PetVec,Solvec,ierr)
!        call VecGetValues(SolVec, n, tempi, out2, ierr)
!
!!! Step 6: Compute
!    Gi = Fg - matmul(Agi,out2)
!
!!! Rs & Rs^T: matrix camputation
!    call create_r(pid,nb,nbg,1,Rmat)
!    RSiR = matmul(transpose(Rmat),matmul(Si,Rmat))
!    RGi = matmul(transpose(Rmat),Gi)
!
!!! Step 7 & 8: Gather
!    CALL MPI_REDUCE(RSiR,S,(nbg*1)*(nbg*1),MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!    CALL MPI_REDUCE(RGi,calG,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!! Step 10 : Solve
!    if (pid .eq. 0) then
!        print*, 'Solving Schur-Complement using : PETSc-Sparse-Solver '
!        !call solve(nbg*1,1,S,Ub_g,calG)
!            call GetVecSeq(nbg,calG,PetcalG,SolvecUb_g,tempbg,ierr)
!            call GetMatSeq(nbg,nbg,S,PetS,ierr)
!            call PETScKSP(ksp,pc,PetS,PetcalG,SolvecUb_g,ierr)
!            call VecGetValues(SolvecUb_g, nbg, tempbg, Ub_g, ierr)
!    end if
!
!!! Step 12 : Solve
!    CALL MPI_BCAST(Ub_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!    Ub = matmul(Rmat,Ub_g)
!
!!! Step 13 : Solve
!    if (pid .eq. 0) print*, 'solving thrice using : PETSc-Sparse-Solver '
!    !call solve((np-nb)*1,1,Aii,Ui,Fi-matmul(Aig,Ub))
!        n = np-nb
!        Fii = Fi-matmul(Aig,Ub)
!        call GetVecSeq(n,Fii,PetVec,Solvec,tempi,ierr)
!        call PETScKSP(ksp,pc,PetMat,PetVec,Solvec,ierr)
!        call VecGetValues(SolVec, n, tempi, Ui, ierr)
!
!!!!----------------------------------------------------------------
!!!!PETSc-Assembled-Vector
!!    call GetPetVec(n,PetVec,SolVec,pg,eg,tg,npg,neg,ntg,amp,dbounds,ierr)
!!    call GetPetVecSelf(n,PetVec,SolVec,pg,eg,tg,npg,neg,ntg,amp,dbounds,ierr)
!!    call GetVec(n,fvec,PetVec,Solvec,ierr)      !! Generalize Form
!!    call GetVecSeq(n,fvec,PetVec,Solvec,ierr)   !! Sequential Form
!
!!
!!!!PETSc-Assembled-Matrix
!!    call GetPetMat(n,PetMat, pg, eg, tg, npg, neg, ntg, amp, dbounds, meanc, ierr)
!!    call GetPetMatSelf(n,PetMat, pg, eg, tg, npg, neg, ntg, amp, dbounds, meanc, ierr)
!!    call GetMat(n,Amat,PetMat,ierr)             !! Generalize Form
!!    call GetMatSeq(n,n,Amat,PetMat,ierr)          !! Sequential Form
!!
!!!!PETSc-KSP
!!    call PETScKSP(ksp,pc,PetMat,PetVec,Solvec,ierr)
!!
!!!!----------------------------------------------------------------
!!!!PETSc-Output to Fortran Output
!!    call VecGetValues(SolVec, n, temp1, temp2, ierr)
!!
!!!!----------------------------------------------------------------
!!!! PETSc-Finalize
!    call VecDestroy(PetVec,ierr)
!    call VecDestroy(SolVec,ierr)
!    Call MatDestroy(PetMat,ierr)
!    Call KspDestroy(ksp,ierr)
!
!    call PetscFinalize(ierr)
!
!END SUBROUTINE PETSCc_direct



!!!*********************************************************
!!! Subroutine : Call PETSc Matrix, Vector and Ksp
!!! and solve the linear problem of the form Ax = b
!SUBROUTINE PETScSolverPreAssembled(n,fvec,Amat,temp1,temp2)
!
!#include <petsc/finclude/petscsys.h>
!#include <petsc/finclude/petscvec.h>
!#include <petsc/finclude/petscmat.h>
!#include <petsc/finclude/petscksp.h>
!#include <petsc/finclude/petscpc.h>
!
!Vec              PetVec,SolVec
!Mat              PetMat
!KSP              ksp
!PC               pc
!
!PetscInt         rank,size
!PetscBool        flg
!PetscReal        tol
!PetscInt         n
!PetscErrorCode   ierr
!
!double precision, dimension(n,n) :: Amat
!double precision, dimension(n)   :: fvec
!double precision, dimension(n)   :: U
!double precision, dimension(n)   :: temp2
!integer, dimension(n)            :: temp1
!
!    !!----------------------------------------------------------------
!    !! PETSc-Initialize
!    call PetscInitialize(PETSC_NULL_CHARACTER,ierr)
!    call MPI_Comm_size(PETSC_COMM_WORLD,size,ierr)
!    call MPI_Comm_rank(PETSC_COMM_WORLD,rank,ierr)
!
!    !! PETSc-Hello World
!    WRITE(*,*) 'Hello from PETSc World, rank:',rank, ' of total',size,' processes.'
!
!    !!----------------------------------------------------------------
!    !!PETSc-Vector
!    call GetVec(n,fvec,PetVec,Solvec,ierr)      !! Generalize Form
!    !call GetVecSeq(n,fvec,PetVec,Solvec,ierr)   !! Sequential Form
!    !call GetVecMPI(n,fvec,PetVec,Solvec,ierr)   !! ParallelMPI Form
!
!    !!PETSc-Matrix
!    call GetMat(n,Amat,PetMat,ierr)             !! Generalize Form
!    !call GetMatSeq(n,Amat,PetMat,ierr)          !! Sequential Form
!    !call GetMatMPI(n,Amat,PetMat,ierr)          !! ParallelMPI Form : ERROR
!
!    !!PETSc-KSP
!    call PETScKSP(ksp,pc,PetMat,PetVec,Solvec,ierr)
!
!    !!----------------------------------------------------------------
!    !!PETSc-Output to Fortran Output
!    call VecGetValues(SolVec, n, temp1, temp2, ierr)
!
!    !!----------------------------------------------------------------
!    !! PETSc-Finalize
!    call VecDestroy(PetVec,ierr)
!    call VecDestroy(SolVec,ierr)
!    Call MatDestroy(PetMat,ierr)
!    Call KspDestroy(ksp,ierr)
!!! Add all other destroy for Vec & Mac
!
!call PetscFinalize(ierr)
!
!END SUBROUTINE PETScSolverPreAssembled


!!!***************************************************************************************
!!! PCGM : With Lumped Preconditioner : Using PETSc-KSP-Solver
!!! Algorithm:2 from the report
!!! Only solve part is converted
!
!!!SUBROUTINE PETSc_detlpcgmStd(pid,nb,np,nbg,Aii,Aig,Agi,Agg,Fi,Fg,Ui,Ub,Ub_g,maxiter,tol)
!SUBROUTINE PETSc_detlpcgmStd(pid,p,e,t,np,ne,nt,nb,nbg,amp,dbounds,const_diff,Aig,Agi,Fi,Fg,Ui,Ub,Ub_g)
!
!!use mpi
!
!#include <petsc/finclude/petscsys.h>
!#include <petsc/finclude/petscvec.h>
!#include <petsc/finclude/petscmat.h>
!#include <petsc/finclude/petscksp.h>
!#include <petsc/finclude/petscpc.h>
!
!
!Vec              PetVec,SolVec,Prb,PZb,PetcalG,SolvecUb_g
!Vec              PFi,PFg,PetVeci,SolVeci,SolVecb
!Mat              PAii,PAgg
!KSP              ksp
!PC               pc
!
!PetscInt         rank,size
!PetscBool        flg
!PetscInt         n,m
!!PetscReal        tol
!!PetscErrorCode   ierr
!
!!double precision, dimension(np-nb)   :: temp2
!integer, dimension(np-nb)            :: tempi
!integer, dimension(nbg)              :: tempbg
!integer, dimension(nb)               :: tempb
!
!
!!! Variables Definition
!integer :: pid,np,ne,nt,nb,nbg,ierr,i
!
!double precision :: Aig((np-nb)*1,nb*1),Agi(nb*1,(np-nb)*1)
!double precision :: Fi((np-nb)*1),Fg(nb*1),Ui((np-nb)*1),Ub(nb*1)
!double precision :: Ub_g(nbg*1)
!
!double precision :: rho_next,rho_curr, alpha, beta, err
!double precision :: out2((np-nb)*1), Fii(np-nb)
!double precision :: Gi(nb*1),RGi(nbg*1),Zb(nb*1),Pb(nb*1)
!double precision :: rb_g(nbg*1),rb(nb*1),Minv(nb*1,nb*1)
!double precision :: RZb(nbg*1),Zb_g(nbg*1),Pb_g(nbg*1)
!double precision :: Qb(nb*1),RQb(nbg*1),Qb_g(nbg*1)
!
!integer          :: maxiter = 1000
!double precision :: tol = 1.0d-10
!double precision :: amp, const_diff
!integer, dimension(3,ne)          :: e
!integer, dimension(3,nt)          :: t
!double precision, dimension(2,np) :: p
!double precision, dimension(2,2)   :: dbounds
!!!double precision :: MAii((np-nb)*1,(np-nb)*1),MAgg(nb*1,nb*1)
!!!double precision :: Aii((np-nb)*1,(np-nb)*1),Agg(nb*1,nb*1)
!
!!!!----------------------------------------------------------------
!!! PETSc-Initialize
!call PetscInitialize(PETSC_NULL_CHARACTER,ierr)
!!    call MPI_Comm_size(PETSC_COMM_WORLD,size,ierr)
!!    call MPI_Comm_rank(PETSC_COMM_WORLD,rank,ierr)
!
!!! PETSc-Hello World
!!    WRITE(*,*) 'Hello from PETSc World, rank:',pid !! ' of total',size,' processes.'
!!if (pid .eq. 0) print*, 'Hello from PETSc World '
!
!Ub_g(:) = 0.0d0
!rho_next = 0.0d0
!rho_curr = 0.0d0
!
!!!!-------------------------------------------------------------------------------------------
!!! Cholesky Decomposition of As to solve x = inv(As)*b
!!if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Aii (',(np-nb)*1,')'
!!call dpotrf('L',(np-nb)*1,Aii,(np-nb)*1,ierr)
!!if (ierr .ne. 0) print*, 'Error in factorizing Aii! Processor # ', pid
!!
!!if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Minv(',nb*1,')'
!!call dpotrf('L',nb*1,Minv,nb*1,ierr)
!!if (ierr .ne. 0) print*, 'Error in factorizing Minv! Processor # ', pid
!if (pid .eq. 0) print*, '---------------------------------------------------'
!if (pid .eq. 0) print*, 'Initializing PETSc-Deterministic-Lumped-PCGM-Std...'
!if (pid .eq. 0) print*, '---------------------------------------------------'
!
!
!!!!-------------------------------------------------------------------------------------------
!!! Parallel-Preconditioning effect
!!! Step 3 : Solve
!!out2 = Fi
!!call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,out2,(np-nb)*1,ierr)
!n=np-nb
!call GetVecSeq(n,Fi,PetVeci,SolVeci,tempi,ierr)
!!call GetMatSeq(n,n,Aii,PetMat,ierr)
!!call PETScKSP(ksp,pc,PAii,PetVec,Solvec,ierr)
!!call PETScKSP(ksp,pc,PetMat,PetVec,Solvec,ierr)
!
!!call GetVecSeqOneLevel(PFi,PFg,SolVeci,SolVecb,tempi,tempb,p,e,t,np,ne,nt,nb,amp,dbounds,ierr)
!!call PETScKSP(ksp,pc,PAii,PFi,SolVeci,ierr)
!call GetMatSeqOneLevel(PAii, PAgg, p, e, t, np, ne, nt, nb, dbounds, const_diff, ierr)
!call PETScKSP(ksp,pc,PAii,PetVeci,SolVeci,ierr)
!call VecGetValues(SolVeci, n, tempi, out2, ierr)
!
!
!!! Step 4 : Compute
!call multiply(Agi,out2,Gi,nb*1,(np-nb)*1,1)
!Gi = Fg - Gi
!
!!! Step 5 : Gather
!call getubg(pid,nb,nbg,1,RGi,Gi)
!CALL MPI_REDUCE(RGi,rb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!! Step 6 : Scatter
!CALL MPI_BCAST(rb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call getub(pid,nb,nbg,1,rb_g,rb)
!
!!! Step 7 : Solve
!!Zb = rb
!!call dpotrs('L',nb*1,1,Minv,nb*1,Zb,nb*1,ierr)
!call GetVecSeq(nb,rb,Prb,PZb,tempb,ierr)
!!call GetMatSeq(nb,nb,Agg,PMinv,ierr)
!call PETScKSP(ksp,pc,PAgg,Prb,PZb,ierr)
!call VecGetValues(PZb, nb, tempb, Zb, ierr)
!
!!! Step 8 : Gather
!call getubg(pid,nb,nbg,1,RZb,Zb)
!CALL MPI_REDUCE(RZb,Zb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!! Step 10 & 11 : Compute
!if (pid .eq. 0) Pb_g = Zb_g
!if (pid .eq. 0) rho_next = dot_product(rb_g,Zb_g)
!
!!!!-------------------------------------------------------------------------------------------
!!! Step 12 : Main For Loop for each iteration
!out2(:) = 0.0d0
!do i = 1,maxiter
!
!!! Parallel Matrix-Vector product
!!! Step 14 : Scatter
!CALL MPI_BCAST(Pb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call getub(pid,nb,nbg,1,Pb_g,Pb)
!
!!! Step 15 : Solve
!call multiply(Aig,Pb,out2,(np-nb)*1,nb*1,1)
!!Ui = out2
!!call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,Ui,(np-nb)*1,ierr)
!call GetVecSeq(n,out2,PetVec,Solvec,tempi,ierr)
!call PETScKSP(ksp,pc,PAii,PetVec,Solvec,ierr)
!call VecGetValues(SolVec, n, tempi, Ui, ierr)
!
!
!!! Step 16 : Compute
!call multiply(Agi,Ui,out2,nb*1,(np-nb)*1,1)
!
!!call multiply(Agg,Pb,Qb,nb*1,nb*1,1)
!call GetVecSeq(nb,Pb,Prb,PZb,tempb,ierr)
!call MatMult(PAgg,Prb,PZb,ierr)
!call VecGetValues(PZb, nb, tempb, Qb, ierr)
!
!Qb = Qb - out2
!
!
!!! Step 17 : Gather
!call getubg(pid,nb,nbg,1,RQb,Qb)
!CALL MPI_REDUCE(RQb,Qb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!!!-------------------------------------------------------------------------------------------
!!! Step 18, 19, 20 & 21 : Compute & Update
!if (pid .eq. 0) then
!rho_curr = rho_next
!alpha = rho_curr/dot_product(Qb_g,Pb_g)
!err = alpha*alpha*dot_product(Pb_g,Pb_g)/dot_product(Ub_g,Ub_g)
!Ub_g = Ub_g + alpha*Pb_g
!rb_g = rb_g - alpha*Qb_g
!print*, 'iteration # ', i, ', relative error of ', err
!!!print*, 'and sum of Ub of ', sum(Ub_g)
!end if
!
!!! Step 22 : Exit
!CALL MPI_BCAST(err,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!if (err .lt. tol) exit
!
!!!!-------------------------------------------------------------------------------------------
!!! Parallel-Preconditioning effect
!!! Step 23 : Scatter
!CALL MPI_BCAST(rb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call getub(pid,nb,nbg,1,rb_g,rb)
!
!!! Step 24 : Solve
!!Zb = rb
!!call dpotrs('L',nb*1,1,Minv,nb*1,Zb,nb*1,ierr)
!call GetVecSeq(nb,rb,Prb,PZb,tempb,ierr)
!call PETScKSP(ksp,pc,PAgg,Prb,PZb,ierr)
!call VecGetValues(PZb, nb, tempb, Zb, ierr)
!
!!! Step 25 : Gather
!call getubg(pid,nb,nbg,1,RZb,Zb)
!CALL MPI_REDUCE(RZb,Zb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!! Step 26, 27 & 28 : Compute & Update
!if (pid .eq. 0) then
!rho_next = dot_product(rb_g,Zb_g)
!beta = rho_next/rho_curr
!Pb_g = Zb_g + beta*Pb_g
!end if
!end do
!!! Step 32 : Output : Global interface solution vector
!
!!!!-------------------------------------------------------------------------------------------
!!! Step 33 : Scatter
!CALL MPI_BCAST(Ub_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call getub(pid,nb,nbg,1,Ub_g,Ub)
!
!!! Step 34 : Solve
!call multiply(Aig,Ub,out2,(np-nb)*1,nb*1,1)
!!Ui = Fi-out2
!!call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,Ui,(np-nb)*1,ierr)
!Fii = Fi-out2
!call GetVecSeq(n,Fii,PetVec,Solvec,tempi,ierr)
!call PETScKSP(ksp,pc,PAii,PetVec,Solvec,ierr)
!call VecGetValues(SolVec, n, tempi, Ui, ierr)
!
!
!!! Step 36 : Output : Local interface & interior solution vectors
!
!!!!----------------------------------------------------------------
!!!! PETSc-Finalize
!call VecDestroy(Prb,ierr)
!call VecDestroy(PZb,ierr)
!Call MatDestroy(PAgg,ierr)
!call VecDestroy(PetVec,ierr)
!call VecDestroy(PetVeci,ierr)
!call VecDestroy(SolVec,ierr)
!call VecDestroy(SolVeci,ierr)
!Call MatDestroy(PAii,ierr)
!Call KspDestroy(ksp,ierr)
!
!call PetscFinalize(ierr)
!
!END SUBROUTINE PETSc_detlpcgmStd


!!!***************************************************************************************
!!! The Preconditioned Conjugate Gradient Method (PCGM) :
!!! With Two Level Neumann-Neumann Preconditioner : Neumann-Neumann with Coarse Grid
!!! Algorithm:5 from the report
!
!SUBROUTINE solve_detnncpcgm(pid,nb,np,nbg,nri,nci,nbgc,Aii,Aig,Agi,Agg,Air,Aic, &
!Ari,Aci,Arr,Acc,Arc,Acr,Fi,Fg,Ui,Ub,Ub_g,tol)
!
!use mpi
!
!!! Variable Definitions
!integer :: maxiter = 100
!integer :: pid,nb,np,nbg,ierr,i,j,nci,nri,nbgc
!
!double precision :: Aii((np-nb)*1,(np-nb)*1),Aig((np-nb)*1,nb*1)
!double precision :: Agi(nb*1,(np-nb)*1),Agg(nb*1,nb*1)
!double precision :: Fi((np-nb)*1),Fg(nb*1),Ui((np-nb)*1),Ub(nb*1)
!double precision :: rho_next,rho_curr, alpha, beta, err,residual
!double precision :: Gi(nb*1),yb(nb*1),RGi(nbg*1),out2((np-nb)*1)
!
!double precision :: rb_g(nbg*1),rb(nb*1),Minv(nb*1,nb*1)
!double precision :: RZb(nbg*1),Zb_g(nbg*1),Pb_g(nbg*1),Pb(nb*1)
!double precision :: Qb(nb*1),RQb(nbg*1),Qb_g(nbg*1)
!
!double precision :: Air((np-nb)*1,(nb-nci)*1), Aic((np-nb)*1,nci*1)  !!*
!double precision :: Arr((nb-nci)*1,(nb-nci)*1), Acc(nci*1,nci*1)
!double precision :: Ari((nb-nci)*1,(np-nb)*1), Aci(nci*1,(np-nb)*1)
!double precision :: Arc((nb-nci)*1,nci*1), Acr(nci*1,(nb-nci)*1)
!
!double precision :: Dmat(nb*1,nb*1), RcSmat(nci*1,nb*1)
!double precision :: RrSmat(nri*1,nb*1), BcSmat(nci*1,nbgc*1)
!double precision :: BcSmatT(nbgc*1,nci*1),FrS(nri*1), FcS(nci*1)
!double precision :: RcSmatT(nb*1,nci*1), RrSmatT(nb*1,nri*1)
!
!double precision :: v1(nri*1), DcBc(nbgc*1), dcS(nci*1)
!double precision :: Dc(nbgc*1), Zc(nbgc*1), ZcS(nci*1)
!double precision :: v2(nri*1), ZrS(nri*1), Zr2(nb*1)
!double precision :: Zc2(nb*1), Zs(nb*1), ZsD(nb*1), out12((np-nci)*1)
!double precision :: Amat((np-nci)*1,(np-nci)*1), ybc((np-nci)*1)
!
!double precision :: u11((np-nb)*1),u12((np-nb)*1),u13(nri*1)
!double precision :: u14(nri*1), u23(nci*1), u24(nci*1)
!double precision :: Minc(nci*1,nci*1),Ub_g(nbg*1),tol
!double precision :: tolc = 1.0d-4
!
!!!-----------------------------------------------------------------------------------------------
!!! To create Block Matrix Amat, used for Dirichlet & Naumann Solve
!Amat(1:(np-nb)*1,1:(np-nb)*1) = Aii
!Amat(1:(np-nb)*1,((np-nb)*1+1):(np-nci)*1) = Air
!Amat(((np-nb)*1+1):(np-nci)*1,1:(np-nb)*1) = Ari
!Amat(((np-nb)*1+1):(np-nci)*1,((np-nb)*1+1):(np-nci)*1) = Arr
!
!!! Initiate Array    !!Minv = Agg
!Ub_g(:) = 0.0d0
!Minc = Acc
!
!rho_next = 0.0d0
!rho_curr = 0.0d0
!
!!!-----------------------------------------------------------------------------------------------
!!! Cholesky Decomposition of As to solve x = inv(As)*b
!if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Aii (',(np-nb)*1,')'
!call dpotrf('L',(np-nb)*1,Aii,(np-nb)*1,ierr)
!if (ierr .ne. 0) print*, 'Error in factorizing Aii! Processor # ', pid
!
!if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Amat(',(np-nci)*1,')'
!call dpotrf('L',(np-nci)*1,Amat,(np-nci)*1,ierr)
!if (ierr .ne. 0) print*, 'Error in factorizing Amat! Processor # ', pid
!
!if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Acc(',nci*1,')'
!call dpotrf('L',nci*1,Minc,nci*1,ierr)
!if (ierr .ne. 0) print*, 'Error in factorizing Acc! Processor # ', pid
!
!!!----------------------------------------------------------------------------------------------
!if (pid .eq. 0) print*, '------------------------------------------------------------'
!if (pid .eq. 0) print*, 'Initializing Deterministic-Two-Level-Neumann-Neumann-PCGM...'
!if (pid .eq. 0) print*, '------------------------------------------------------------'
!
!!! Step 3 : Solve
!out2 = Fi
!call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,out2,(np-nb)*1,ierr)
!
!!! Step 4 : Compute
!call multiply(Agi,out2,Gi,nb*1,(np-nb)*1,1)
!Gi = Fg - Gi
!
!!! Step 5 : Gather
!call getubg(pid,nb,nbg,1,RGi,Gi)
!CALL MPI_ALLREDUCE(RGi,rb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
!!!CALL MPI_REDUCE(RGi,rb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!!-----------------------------------------------------------------------------------------------
!!! Uncomment this section for Residual Calculation !!!!!
!!!-----------------------------------------------------------------------------------------------
!!if (pid .eq. 0) then
!!residual = SQRT(dot_product(rb_g,rb_g))
!!open (unit=7,file="residual.dat",action="write",status="replace")
!!print*,residual
!!write (7,*), residual
!!close (7)
!!end if
!
!!!-----------------------------------------------------------------------------------------------
!!! Two-Level Newmann-Newmann Precondtioner: AD
!!! Step 6 : Preconditioning : Using : Algorithm 7 from the report
!
!!! Sub-Step 3 : Scatter
!call getub(pid,nb,nbg,1,rb_g,rb)
!
!!! Sub-Step 4 : Weighting
!call getBDM(pid, nb, Dmat)
!call multiply(Dmat,rb,yb,nb*1,nb*1,1)
!
!!! Sub-Step 5 & 6 : Compute
!call getRrS(pid, nb, nri, RrSmat)
!call multiply(RrSmat,yb,FrS,nri*1,nb*1,1)   !FrS = matmul(RrSmat,yb) !error here
!call getRcS(pid, nb, nci, RcSmat)
!call multiply(RcSmat,yb,FcS,nci*1,nb*1,1)   !FcS = matmul(RcSmat,yb)
!
!!!-----------------------------------------------------------------------------------------------
!!! Sub-Step 7 : Solve
!ybc(:) = 0.0d0
!ybc(((np-nb)*1+1):(np-nci)*1) = FrS
!out12 = ybc
!call dpotrs('L',(np-nci)*1,1,Amat,(np-nci)*1,out12,(np-nci)*1,ierr)
!v1 = out12(((np-nb)*1+1):(np-nci)*1)
!
!!!!------------------- Section3/Parallel MatrixVector Product ---------------------!!!
!!!! Scr*v1 = [Acr - (Aci *inv(Aii)*Air)]*v1
!!! Sub-Step 8 : Compute
!call multiply(Air,v1,u11,(np-nb)*1,nri*1,1)
!u12 = u11
!call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,u12,(np-nb)*1,ierr)
!call multiply(Aci,u12,u23,nci*1,(np-nb)*1,1)
!call multiply(Acr,v1,u24,nci*1,nri*1,1)
!dcS = u24 - u23
!
!!! Sub-Step 9 : Update
!dcS = FcS - dcS
!
!!! Sub-Step 10 : Gather
!call getBcS(pid, nci, nbgc, BcSmat)
!BcSmatT = TRANSPOSE(BcSmat)
!call multiply(BcSmatT,dcS,DcBc,nbgc*1,nci*1,1)
!CALL MPI_ALLREDUCE(DcBc,Dc,nbgc*1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
!!!CALL MPI_REDUCE(DcBc,Dc,nbgc*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!!-----------------------------------------------------------------------------------------------
!!! Sub-Step 12 : Coarse Problem: LUMPED-PCGM : Algorithm 9 from the report : Fcc Zc = Dc
!!!-----------------------------------------------------------------------------------------------
!call solve_coarsepcgm(pid,nb,np,nci,nri,nbg,nbgc,1,BcSmat,BcSmatT,Aii,Acc, &
!Aic,Air,Aci,Ari,Arc,Acr,Amat,Minc,Dc,Zc,tolc)
!
!!!-----------------------------------------------------------------------------------------------
!!! Sub-Step 14 : Scatter
!CALL MPI_BCAST(Zc,nbgc*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call multiply(BcSmat,Zc,ZcS,nci*1,nbgc*1,1)           !! ZcS = matmul(BcSmat,Zc)
!
!!!!-------------------Section1/Parallel MatrixVector Product ---------------------!!!
!!!! Src*ZcS = [Arc - (Ari *inv(Aii)*Air)]*ZcS
!!! Sub-Step 15 : Compute
!call multiply(Aic,ZcS,u11,(np-nb)*1,nci*1,1)
!u12 = u11
!call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,u12,(np-nb)*1,ierr)
!call multiply(Ari,u12,u13,nri*1,(np-nb)*1,1)
!call multiply(Arc,ZcS,u14,nri*1,nci*1,1)
!v2 = u14 - u13
!
!!! Sub-Step 16 : Update
!v2 = FrS - v2
!
!!!-----------------------------------------------------------------------------------------------
!!!! Solving Naumann-Naumann Problem: solve(nri*1,1,Srr,ZrS,v2)
!!!-----------------------------------------------------------------------------------------------
!!! Sub-Step 17 : Solve
!ybc(((np-nb)*1+1):(np-nci)*1) = v2
!out12 = ybc
!call dpotrs('L',(np-nci)*1,1,Amat,(np-nci)*1,out12,(np-nci)*1,ierr)
!ZrS = out12(((np-nb)*1+1):(np-nci)*1)
!
!!!-----------------------------------------------------------------------------------------------
!!! Sub-Step 18 & 19 : Compute
!RcSmatT = TRANSPOSE(RcSmat)
!RrSmatT = TRANSPOSE(RrSmat)
!call multiply(RrSmatT,ZrS,Zr2,nb*1,nri*1,1)
!call multiply(RcSmatT,ZcS,Zc2,nb*1,nci*1,1)
!
!!! Sub-Step 20 : Update
!Zs = Zr2 + Zc2
!
!!! Sub-Step 21 : Weighting
!ZsD = matmul(Dmat,Zs)
!
!!! Sub-Step 22 : Gather
!call getubg(pid,nb,nbg,1,RZb,ZsD)
!CALL MPI_REDUCE(RZb,Zb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!!-----------------------------------------------------------------------------------------------
!!!-----------------------------------------------------------------------------------------------
!!! Step 8 : Compute
!if (pid .eq. 0) Pb_g = Zb_g
!if (pid .eq. 0) rho_next = dot_product(rb_g,Zb_g)
!
!!!-----------------------------------------------------------------------------------------------
!!! Step 10 : For loop : Main Coarse iterations
!out2(:) = 0.0d0
!do i = 1,maxiter
!
!!! Step 12 : Scatter
!CALL MPI_BCAST(Pb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call getub(pid,nb,nbg,1,Pb_g,Pb)
!
!!! Step 13 : Solve
!call multiply(Aig,Pb,out2,(np-nb)*1,nb*1,1)
!Ui = out2
!call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,Ui,(np-nb)*1,ierr)
!
!!! Step 14 : Compute
!call multiply(Agi,Ui,out2,nb*1,(np-nb)*1,1)
!call multiply(Agg,Pb,Qb,nb*1,nb*1,1)
!Qb = Qb - out2
!
!!! Step 15 : Gather
!call getubg(pid,nb,nbg,1,RQb,Qb)
!CALL MPI_REDUCE(RQb,Qb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!! Step 16, 17, 18 & 19 : Compute & Update
!if (pid .eq. 0) then
!rho_curr = rho_next
!alpha = rho_curr/dot_product(Qb_g,Pb_g)
!err = alpha*alpha*dot_product(Pb_g,Pb_g)/dot_product(Ub_g,Ub_g)
!Ub_g = Ub_g + alpha*Pb_g
!rb_g = rb_g - alpha*Qb_g
!
!!!-----------------------------------------------------------------------------------------------
!!!  Uncomment this section for Residual Calculation !!!!!
!!!-----------------------------------------------------------------------------------------------
!!residual = SQRT(dot_product(rb_g,rb_g))
!!print*,residual
!!open(unit=7,file="residual.dat", position="append", status='old')
!!write (7,*), residual
!!close (7)
!
!!!-----------------------------------------------------------------------------------------------
!!! Step 20 : Exit
!print*, '----------------'
!print*, 'Main Iteration #',i, ', relative error of ',err
!print*, '----------------'
!!!print*, 'and sum of Ub of ', sum(Ub_g)
!end if
!
!CALL MPI_BCAST(err,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!if (err .lt. tol) exit
!
!!!-----------------------------------------------------------------------------------------------
!!! Two-Level Newmann-Newmann Precondtioner: AD
!!! Step 21 : Preconditioning : Using : Algorithm 7 from the report
!!! Sub-Step 3 : Scatter
!CALL MPI_BCAST(rb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call getub(pid,nb,nbg,1,rb_g,rb)                  ! -> rb
!
!!! Sub-Step 4 : Weighting
!call multiply(Dmat,rb,yb,nb*1,nb*1,1)       ! yb = matmul(Dmat,rb)
!
!!! Sub-Step 5 & 6 : Compute
!call multiply(RrSmat,yb,FrS,nri*1,nb*1,1)   !FrS = matmul(RrSmat,yb) !
!call multiply(RcSmat,yb,FcS,nci*1,nb*1,1)   !FcS = matmul(RcSmat,yb)
!
!!!-----------------------------------------------------------------------------------------------
!!!call solve(nri*1,1,Srr,v1,FrS)                    ! -> v1
!!! Sub-Step 7 : Solve
!!! ybc(:) = 0.0d0
!ybc(((np-nb)*1+1):(np-nci)*1) = FrS
!out12 = ybc
!call dpotrs('L',(np-nci)*1,1,Amat,(np-nci)*1,out12,(np-nci)*1,ierr)
!v1 = out12(((np-nb)*1+1):(np-nci)*1)
!
!!!!------------------- Section3/Parallel MatrixVector Product ---------------------!!!
!!!! Scr*v1 = [Acr - (Aci *inv(Aii)*Air)]*v1
!!! Sub-Step 8 : Compute
!call multiply(Air,v1,u11,(np-nb)*1,nri*1,1)
!u12 = u11
!call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,u12,(np-nb)*1,ierr)
!call multiply(Aci,u12,u23,nci*1,(np-nb)*1,1)
!call multiply(Acr,v1,u24,nci*1,nri*1,1)
!dcS = u24 - u23
!
!!! Sub-Step 9 : Update
!dcS = FcS - dcS
!
!!! Sub-Step 10 : Gather
!call multiply(BcSmatT,dcS,DcBc,nbgc*1,nci*1,1)        !! to make Ro = 0 use DcBc(:) = 0.0d0
!CALL MPI_ALLREDUCE(DcBc,Dc,nbgc*1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
!!!CALL MPI_REDUCE(DcBc,Dc,nbgc*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!!-----------------------------------------------------------------------------------------------
!!! Sub-Step 12 : Coarse Problem: LUMPED-PCGM : Algorithm 9 from the report
!!!-----------------------------------------------------------------------------------------------
!call solve_coarsepcgm(pid,nb,np,nci,nri,nbg,nbgc,1,BcSmat,BcSmatT,Aii,Acc, &
!Aic,Air,Aci,Ari,Arc,Acr,Amat,Minc,Dc,Zc,tolc)
!
!!!-----------------------------------------------------------------------------------------------
!!! Sub-Step 14 : Scatter
!CALL MPI_BCAST(Zc,nbgc*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call multiply(BcSmat,Zc,ZcS,nci*1,nbgc*1,1)           !! ZcS = matmul(BcSmat,Zc)
!
!!!!-------------------Section1/Parallel MatrixVector Product ---------------------!!!
!!!! Src*ZcS = [Arc - (Ari *inv(Aii)*Air)]*ZcS
!!! Sub-Step 15 : Compute
!call multiply(Aic,ZcS,u11,(np-nb)*1,nci*1,1)
!u12 = u11
!call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,u12,(np-nb)*1,ierr)
!call multiply(Ari,u12,u13,nri*1,(np-nb)*1,1)
!call multiply(Arc,ZcS,u14,nri*1,nci*1,1)
!v2 = u14 - u13
!
!!! Sub-Step 16 : Update
!v2 = FrS - v2
!
!!!-----------------------------------------------------------------------------------------------
!!!-----------------------------------------------------------------------------------------------
!!! Sub-Step 17 : Solve
!ybc(((np-nb)*1+1):(np-nci)*1) = v2
!out12 = ybc
!call dpotrs('L',(np-nci)*1,1,Amat,(np-nci)*1,out12,(np-nci)*1,ierr)
!ZrS = out12(((np-nb)*1+1):(np-nci)*1)
!
!!!-----------------------------------------------------------------------------------------------
!!! Sub-Step 18 & 19 : Compute
!call multiply(RrSmatT,ZrS,Zr2,nb*1,nri*1,1)
!call multiply(RcSmatT,ZcS,Zc2,nb*1,nci*1,1)
!
!!! Sub-Step 20 : Update
!Zs = Zr2 + Zc2
!
!!! Sub-Step 21 : Weighting
!ZsD = matmul(Dmat,Zs)                      !! call multiply(Dmat,Zs,ZsD,nb*1,nb*1,1)
!
!!! Sub-Step : Gather
!call getubg(pid,nb,nbg,1,RZb,ZsD)
!CALL MPI_REDUCE(RZb,Zb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!!! Preconditioning Ends Here
!
!!!-----------------------------------------------------------------------------------------------
!!! Step 22, 23 & 24 : Compute & Update
!if (pid .eq. 0) then
!rho_next = dot_product(rb_g,Zb_g)
!beta = rho_next/rho_curr
!Pb_g = Zb_g + beta*Pb_g
!end if
!end do
!!! Main PCGM -iterations ends here
!!!-----------------------------------------------------------------------------------------------
!!!!-----------------------------------------------------------------------------------------------
!
!!! Step 28 : Scatter
!CALL MPI_BCAST(Ub_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call getub(pid,nb,nbg,1,Ub_g,Ub)
!
!!! Step 29 : Compute & Solve
!call multiply(Aig,Ub,out2,(np-nb)*1,nb*1,1)
!Ui = Fi-out2
!call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,Ui,(np-nb)*1,ierr)
!
!
!END SUBROUTINE solve_detnncpcgm
!!!!-----------------------------------------------------------------------------------------------
!
!
!
!
!
!SUBROUTINE solve_detlpcgm(pid,nb,np,nbg,Aii,Aig,Agi,Agg,Fi,Fg,Ui,Ub,Ub_g,maxiter,tol)
!
!use mpi
!
!!! Variables Definition
!integer :: pid,nb,np,nbg,maxiter,ierr,i
!
!double precision :: Aii((np-nb)*1,(np-nb)*1),Aig((np-nb)*1,nb*1)
!double precision :: Agi(nb*1,(np-nb)*1),Agg(nb*1,nb*1)
!double precision :: Fi((np-nb)*1),Fg(nb*1),Ui((np-nb)*1),Ub(nb*1)
!double precision :: Ub_g(nbg*1),tol
!
!double precision :: rho_next,rho_curr, alpha, beta, err
!double precision :: out2((np-nb)*1)
!double precision :: Gi(nb*1),RGi(nbg*1),Zb(nb*1),Pb(nb*1)
!double precision :: rb_g(nbg*1),rb(nb*1),Minv(nb*1,nb*1)
!double precision :: RZb(nbg*1),Zb_g(nbg*1),Pb_g(nbg*1)
!double precision :: Qb(nb*1),RQb(nbg*1),Qb_g(nbg*1)
!
!Ub_g(:) = 0.0d0
!Minv = Agg
!rho_next = 0.0d0
!rho_curr = 0.0d0
!
!!!!-------------------------------------------------------------------------------------------
!!! Cholesky Decomposition of As to solve x = inv(As)*b
!if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Aii (',(np-nb)*1,')'
!call dpotrf('L',(np-nb)*1,Aii,(np-nb)*1,ierr)
!if (ierr .ne. 0) print*, 'Error in factorizing Aii! Processor # ', pid
!
!if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Minv(',nb*1,')'
!call dpotrf('L',nb*1,Minv,nb*1,ierr)
!if (ierr .ne. 0) print*, 'Error in factorizing Minv! Processor # ', pid
!
!if (pid .eq. 0) print*, '-----------------------------------------'
!if (pid .eq. 0) print*, 'Initializing Deterministic-Lumped-PCGM...'
!if (pid .eq. 0) print*, '-----------------------------------------'
!
!!!!-------------------------------------------------------------------------------------------
!!! Parallel-Preconditioning effect
!!! Step 3 : Solve
!out2 = Fi
!call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,out2,(np-nb)*1,ierr)
!
!!! Step 4 : Compute
!call multiply(Agi,out2,Gi,nb*1,(np-nb)*1,1)
!Gi = Fg - Gi
!
!!! Step 5 : Gather
!call getubg(pid,nb,nbg,1,RGi,Gi)
!CALL MPI_REDUCE(RGi,rb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!! Step 6 : Scatter
!CALL MPI_BCAST(rb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call getub(pid,nb,nbg,1,rb_g,rb)
!
!!! Step 7 : Solve
!Zb = rb
!call dpotrs('L',nb*1,1,Minv,nb*1,Zb,nb*1,ierr)
!
!!! Step 8 : Gather
!call getubg(pid,nb,nbg,1,RZb,Zb)
!CALL MPI_REDUCE(RZb,Zb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!! Step 10 & 11 : Compute
!if (pid .eq. 0) Pb_g = Zb_g
!if (pid .eq. 0) rho_next = dot_product(rb_g,Zb_g)
!
!!!!-------------------------------------------------------------------------------------------
!!! Step 12 : Main For Loop for each iteration
!out2(:) = 0.0d0
!do i = 1,maxiter
!
!!! Parallel Matrix-Vector product
!!! Step 14 : Scatter
!CALL MPI_BCAST(Pb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call getub(pid,nb,nbg,1,Pb_g,Pb)
!
!!! Step 15 : Solve
!call multiply(Aig,Pb,out2,(np-nb)*1,nb*1,1)
!Ui = out2
!call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,Ui,(np-nb)*1,ierr)
!
!!! Step 16 : Compute
!call multiply(Agi,Ui,out2,nb*1,(np-nb)*1,1)
!call multiply(Agg,Pb,Qb,nb*1,nb*1,1)
!Qb = Qb - out2
!
!!! Step 17 : Gather
!call getubg(pid,nb,nbg,1,RQb,Qb)
!CALL MPI_REDUCE(RQb,Qb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!!!-------------------------------------------------------------------------------------------
!!! Step 18, 19, 20 & 21 : Compute & Update
!if (pid .eq. 0) then
!rho_curr = rho_next
!alpha = rho_curr/dot_product(Qb_g,Pb_g)
!err = alpha*alpha*dot_product(Pb_g,Pb_g)/dot_product(Ub_g,Ub_g)
!Ub_g = Ub_g + alpha*Pb_g
!rb_g = rb_g - alpha*Qb_g
!print*, 'iteration # ', i, ', relative error of ', err
!!!print*, 'and sum of Ub of ', sum(Ub_g)
!end if
!
!!! Step 22 : Exit
!CALL MPI_BCAST(err,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!if (err .lt. tol) exit
!
!!!!-------------------------------------------------------------------------------------------
!!! Parallel-Preconditioning effect
!!! Step 23 : Scatter
!CALL MPI_BCAST(rb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call getub(pid,nb,nbg,1,rb_g,rb)
!
!!! Step 24 : Solve
!Zb = rb
!call dpotrs('L',nb*1,1,Minv,nb*1,Zb,nb*1,ierr)
!
!!! Step 25 : Gather
!call getubg(pid,nb,nbg,1,RZb,Zb)
!CALL MPI_REDUCE(RZb,Zb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!! Step 26, 27 & 28 : Compute & Update
!if (pid .eq. 0) then
!rho_next = dot_product(rb_g,Zb_g)
!beta = rho_next/rho_curr
!Pb_g = Zb_g + beta*Pb_g
!end if
!end do
!!! Step 32 : Output : Global interface solution vector
!
!!!!-------------------------------------------------------------------------------------------
!!! Step 33 : Scatter
!CALL MPI_BCAST(Ub_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call getub(pid,nb,nbg,1,Ub_g,Ub)
!
!!! Step 34 : Solve
!call multiply(Aig,Ub,out2,(np-nb)*1,nb*1,1)
!Ui = Fi-out2
!call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,Ui,(np-nb)*1,ierr)
!!! Step 36 : Output : Local interface & interior solution vectors
!
!END SUBROUTINE solve_detlpcgm
!
!!!***************************************************************************************
!!! Coarse Problem: Lumped-PCGM Solver
!
!SUBROUTINE solve_coarsepcgm(pid,nb,np,nci,nri,nbg,nbgc,npceout,BcSmat,BcSmatT,Aii,Acc, &
!Aic,Air,Aci,Ari,Arc,Acr,Amat,Minc,Dc,Zc,tolc)
!
!use mpi
!
!integer :: maxiter = 100
!integer :: pid,nb,np,nbg,ierr,j,npceout,nci,nri,nbgc
!double precision :: tolc
!
!double precision :: Aii((np-nb)*npceout,(np-nb)*npceout), Acc(nci*npceout,nci*npceout)
!double precision :: Air((np-nb)*npceout,(nb-nci)*npceout), Aic((np-nb)*npceout,nci*npceout)
!double precision :: Ari((nb-nci)*npceout,(np-nb)*npceout), Aci(nci*npceout,(np-nb)*npceout)
!double precision :: Arc((nb-nci)*npceout,nci*npceout), Acr(nci*npceout,(nb-nci)*npceout)
!double precision :: BcSmat(nci*npceout,nbgc*npceout), BcSmatT(nbgc*npceout,nci*npceout)
!double precision :: Amat((np-nci)*npceout,(np-nci)*npceout)
!double precision :: Dc(nbgc*npceout), Zc(nbgc*npceout)
!
!double precision :: u11((np-nb)*npceout),u12((np-nb)*npceout),u13(nri*npceout)
!double precision :: u14(nri*npceout),DcR1(nri*npceout),DcR2(nri*npceout),u22((np-nci)*npceout)
!double precision :: u23(nci*npceout),u24(nci*npceout),DcR3(nci*npceout),DcR4(nci*npceout)
!double precision :: Minc(nci*npceout,nci*npceout),Pb_gc(nbgc*npceout),out3c((np-nci)*npceout)
!double precision :: RZbc(nbgc*npceout), DcR(nci*npceout),out13(nci*npceout),Zb_gc(nbgc*npceout)
!double precision :: Qbr(nci*npceout),RQbc(nbgc*npceout),Qb_gc(nbgc*npceout)
!double precision :: rho_nextc,rho_currc, alphac, betac, errc
!
!rho_nextc = 0.0d0
!rho_currc = 0.0d0
!
!!!----------------------------------------------------------------------------------------
!!!STEP 2 : Preconditioning
!!if (pid .eq. 0) print*, 'PCGM for CourseProblem...'
!!!STEP 3 : Scatter
!call multiply(BcSmat,Dc,DcR,nci*npceout,nbgc*npceout,1)
!!!STEP 4 : Solve
!out13 = DcR
!call dpotrs('L',nci*npceout,1,Minc,nci*npceout,out13,nci*npceout,ierr)
!!!STEP 5 : Gather
!call multiply(BcSmatT,out13,RZbc,nbgc*npceout,nci*npceout,1)
!CALL MPI_REDUCE(RZbc,Zb_gc,nbgc*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!!STEP 7 & 8 : Compute
!if (pid .eq. 0) Pb_gc = Zb_gc
!if (pid .eq. 0) rho_nextc = dot_product(Dc,Zb_gc)
!
!!!--------------------------------------------------------------------------------------------
!!!STEP 9 : Main Iteration
!Zc(:) = 0.0d0
!do j = 1,maxiter
!
!!!STEP 11 : Scatter
!CALL MPI_BCAST(Pb_gc,nbgc*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call multiply(BcSmat,Pb_gc,DcR,nci*npceout,nbgc*npceout,1)
!
!!!STEP 12 : Compute
!!!!-------------------Section1/Parallel MatrixVector Product ---------------------!!!
!!!! Src*v1 = [Arc - (Ari *inv(Aii)*Aic)]*DcR
!call multiply(Aic,DcR,u11,(np-nb)*npceout,nci*npceout,1)
!u12 = u11
!call dpotrs('L',(np-nb)*npceout,1,Aii,(np-nb)*npceout,u12,(np-nb)*npceout,ierr)
!call multiply(Ari,u12,u13,nri*npceout,(np-nb)*npceout,1)
!call multiply(Arc,DcR,u14,nri*npceout,nci*npceout,1)
!DcR1 = u14 - u13
!
!!!STEP 13 : Solve
!!!!-------------------Section2/Parallel MatrixVector Product---------------------!!!
!!!! inv(Srr)*DcR2
!u22(:) = 0.0d0
!u22(((np-nb)*npceout+1):(np-nci)*npceout)=DcR1
!out3c = u22
!call dpotrs('L',(np-nci)*npceout,1,Amat,(np-nci)*npceout,out3c,(np-nci)*npceout,ierr)
!DcR2 = out3c(((np-nb)*npceout+1):(np-nci)*npceout)
!
!!!STEP 14 : Compute
!!!!-------------------Section3/Parallel MatrixVector Product ---------------------!!!
!!!! Scr*DcR2 = [Acr - (Aci *inv(Aii)*Air)]*DcR2
!call multiply(Air,DcR2,u11,(np-nb)*npceout,nri*npceout,1)
!u12 = u11
!call dpotrs('L',(np-nb)*npceout,1,Aii,(np-nb)*npceout,u12,(np-nb)*npceout,ierr)
!call multiply(Aci,u12,u23,nci*npceout,(np-nb)*npceout,1)
!call multiply(Acr,DcR2,u24,nci*npceout,nri*npceout,1)
!DcR3 = u24 - u23
!
!!!STEP 15 : Compute
!!!!-------------------Section4/Parallel MatrixVector Product ---------------------!!!
!!!! Scc*DcR = [Acc - (Aci *inv(Aii)*Aic)]*DcR
!call multiply(Aic,DcR,u11,(np-nb)*npceout,nci*npceout,1)
!u12 = u11
!call dpotrs('L',(np-nb)*npceout,1,Aii,(np-nb)*npceout,u12,(np-nb)*npceout,ierr)
!call multiply(Aci,u12,u23,nci*npceout,(np-nb)*npceout,1)
!call multiply(Acc,DcR,u24,nci*npceout,nci*npceout,1)
!DcR4 = u24 - u23
!
!!!-------------------------------------------------------------------------------------------------
!!!STEP 16 : Update
!Qbr = DcR4 - DcR3
!!!STEP 17 : Gather
!call multiply(BcSmatT,Qbr,RQbc,nbgc*npceout,nci*npceout,1)
!CALL MPI_REDUCE(RQbc,Qb_gc,nbgc*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!!STEP 19 to 22 : Compute & Update
!if (pid .eq. 0) then
!rho_currc = rho_nextc
!alphac = rho_currc/dot_product(Qb_gc,Pb_gc)
!errc = alphac*alphac*dot_product(Pb_gc,Pb_gc)/dot_product(Zc,Zc)
!Zc = Zc + alphac*Pb_gc
!Dc = Dc - alphac*Qb_gc
!!print*, 'iteration # ',j,'relative error of', errc
!end if
!!!STEP 23 : Exit
!CALL MPI_BCAST(errc,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!if (errc .lt. tolc) exit
!
!!!STEP 24: Preconditioing
!CALL MPI_BCAST(Dc,nbgc*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!!!STEP 25 : Scatter
!call multiply(BcSmat,Dc,DcR,nci*npceout,nbgc*npceout,1)
!!!STEP 26 : Solve
!out13 = DcR
!call dpotrs('L',nci*npceout,1,Minc,nci*npceout,out13,nci*npceout,ierr)
!!!STEP 27 : Gather
!call multiply(BcSmatT,out13,RZbc,nbgc*npceout,nci*npceout,1)
!CALL MPI_REDUCE(RZbc,Zb_gc,nbgc*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!!-------------------------------------------------------------------------------------------------
!!!STEP 29 to 31 : Compute & Update
!if (pid .eq. 0) then
!rho_nextc = dot_product(Dc,Zb_gc)
!betac = rho_nextc/rho_currc
!Pb_gc = Zb_gc + betac*Pb_gc
!end if
!end do
!!! if (pid .eq. 0) print*, 'iteration # ',j,'relative error of', errc
!!! STEP 32 : Iteration End
!
!END SUBROUTINE solve_coarsepcgm
!!!!----------------------------------------------------------------------------------------------
!
!
!
!!!***************************************************************************************
!!! The Direct Sub-structuring Method :
!!! Algorithm:1 from the report
!SUBROUTINE solve_direct(pid,nb,np,nbg,npceout,Aii,Aig,Agi,Agg,Fi,Fg,Ui,Ub,Ub_g)
!
!use mpi
!
!!! Variables Definition
!integer :: pid,nb,np,npceout,nbg, ierr
!double precision :: Aii((np-nb)*npceout,(np-nb)*npceout),Aig((np-nb)*npceout,nb*npceout)
!double precision :: Agi(nb*npceout,(np-nb)*npceout),Agg(nb*npceout,nb*npceout)
!double precision :: Fi((np-nb)*npceout),Fg(nb*npceout),Ui((np-nb)*npceout),Ub(nb*npceout)
!double precision :: out1((np-nb)*npceout,nb*npceout),out2((np-nb)*npceout),RGi(nbg*npceout)
!double precision :: Si(nb*npceout,nb*npceout), Gi(nb*npceout), Rmat(nb*npceout,nbg*npceout)
!double precision :: RSiR(nbg*npceout,nbg*npceout),S(nbg*npceout,nbg*npceout)
!double precision :: Ub_g(nbg*npceout),calG(nbg*npceout)
!
!!!!-------------------------------------------------------------------------------------------
!!! Step 3: Solve
!if (pid .eq. 0) print*, '----------------------------------------'
!if (pid .eq. 0) print*, 'Initializing Deterministic-Direct-DDM...'
!if (pid .eq. 0) print*, '----------------------------------------'
!
!if (pid .eq. 0) print*, 'solving once' !! , matrix of dimension ',(np-nb)*npceout
!call solve((np-nb)*npceout,nb*npceout,Aii,out1,Aig)
!
!!! Step 4: Compute
!Si = Agg - matmul(Agi,out1)
!
!!! Step 5: Solve
!if (pid .eq. 0) print*, 'solving twice'
!call solve((np-nb)*npceout,1,Aii,out2,Fi)
!
!!! Step 6: Compute
!Gi = Fg - matmul(Agi,out2)
!
!!! Rs & Rs^T: matrix camputation
!call create_r(pid,nb,nbg,npceout,Rmat)
!RSiR = matmul(transpose(Rmat),matmul(Si,Rmat))
!RGi = matmul(transpose(Rmat),Gi)
!
!!! Step 7 & 8: Gather
!CALL MPI_REDUCE(RSiR,S,(nbg*npceout)*(nbg*npceout),MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!CALL MPI_REDUCE(RGi,calG,nbg*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!! Step 10 : Solve
!if (pid .eq. 0) then
!print*, 'Su=g'
!call solve(nbg*npceout,1,S,Ub_g,calG)
!!call solve_woodbury(nbg*npceout,nbg*npceout/2,nbg*npceout-(nbg*npceout/2),S,Ub_g,calG)
!end if
!
!!! Step 12 : Solve
!CALL MPI_BCAST(Ub_g,nbg*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!Ub = matmul(Rmat,Ub_g)
!
!!! Step 13 : Solve
!if (pid .eq. 0) print*, 'solving thrice'
!call solve((np-nb)*npceout,1,Aii,Ui,Fi-matmul(Aig,Ub))
!
!END SUBROUTINE solve_direct

! This is when PETSc PCGM Solver With PETSc Assembly working : Before cleaning up solver
!!!***************************************************************************************
!!! PCGM : With Lumped Preconditioner : Using PETSc-KSP-Solver
!!! Algorithm:2 from the report
!!! Solve + Mat*Vec is converted to PETSc
!
!SUBROUTINE PETSc_detlpcgm(pid,p,e,t,np,ne,nt,nb,nbg,amp,dbounds,const_diff,Ui,Ub,Ub_g,maxiter,tol)
!
!!use mpi
!#include <petsc/finclude/petscsys.h>
!#include <petsc/finclude/petscvec.h>
!#include <petsc/finclude/petscmat.h>
!#include <petsc/finclude/petscksp.h>
!#include <petsc/finclude/petscpc.h>
!
!!! PETSc-Variables Definition
!Vec              SolVeci,SolVecb
!Vec              TempVecb,Pout2
!Vec              Prb,PZb,PPb,PQb,PUb
!KSP              ksp
!PC               pc
!
!Mat              PAii,PAgg,PAig,PAgi
!Vec              PFi,PFg
!PetscInt         rank,size
!PetscBool        flg
!PetscInt         n,m
!PetscScalar      ma
!!PetscReal        tol
!!PetscErrorCode   ierr
!
!!! Fortran-Variables Definition
!integer :: pid,nb,np,nbg,maxiter,ierr,i
!integer, dimension(np-nb)            :: tempi
!integer, dimension(nbg)              :: tempbg
!integer, dimension(nb)               :: tempb
!
!
!double precision :: Ui((np-nb)*1),Ub(nb*1),Ub_g(nbg*1),tol
!double precision :: rho_next,rho_curr, alpha, beta, err
!double precision :: out2((np-nb)*1), Fii(np-nb)
!double precision :: Gi(nb*1),RGi(nbg*1),Zb(nb*1),Pb(nb*1)
!double precision :: rb_g(nbg*1),rb(nb*1),Minv(nb*1,nb*1)
!double precision :: RZb(nbg*1),Zb_g(nbg*1),Pb_g(nbg*1)
!double precision :: Qb(nb*1),RQb(nbg*1),Qb_g(nbg*1)
!!double precision :: MAii((np-nb)*1,(np-nb)*1),MAgg(nb*1,nb*1)
!!double precision :: Aii((np-nb)*1,(np-nb)*1),Aig((np-nb)*1,nb*1)
!!double precision :: Agi(nb*1,(np-nb)*1),Agg(nb*1,nb*1)
!!double precision :: Fi((np-nb)*1),Fg(nb*1)
!
!double precision :: amp, const_diff
!integer                           :: ne, nt
!integer, dimension(3,ne)          :: e
!integer, dimension(3,nt)          :: t
!double precision, dimension(2,np) :: p
!double precision, dimension(2,2)   :: dbounds
!
!!!!----------------------------------------------------------------
!!! PETSc-Initialize
!call PetscInitialize(PETSC_NULL_CHARACTER,ierr)
!
!Ub_g(:) = 0.0d0
!rho_next = 0.0d0
!rho_curr = 0.0d0
!
!!!!-------------------------------------------------------------------------------------------
!if (pid .eq. 0) print*, '-----------------------------------------------'
!if (pid .eq. 0) print*, 'Initializing PETSc-Deterministic-Lumped-PCGM...'
!if (pid .eq. 0) print*, '-----------------------------------------------'
!
!!!----------------------------------------------------------------------------------------------
!!! Standard commands needed for PETSc-KSP-Solve procedure
!!!call GetMatSeq(ni,ni,MAii,PetAii,ierr)
!!!call GetVecSeq(ni,Fi,PetVeci,SolVeci,tempi,ierr)
!!!call PETScKSP(ksp,pc,PetAii,PetVeci,SolVeci,ierr)
!!!call VecGetValues(SolVeci, ni, tempi, out2, ierr)
!
!!!!-------------------------------------------------------------------------------------------
!!! Assemble Subdomain-Level Matrices directly as PETSc Matrices
!n=np-nb
!call GetMatSeqOneLevel(PAii,PAgg,PAig,PAgi, p, e, t, np,ne, nt, nb, dbounds, const_diff, ierr)
!call GetVecSeqOneLevel(PFi,PFg,SolVeci,SolVecb,tempi,tempb,p,e,t,np,ne,nt,nb,amp,dbounds,ierr)
!
!!! Convert Rquired Subdomain-Level Matrices into PETSc Matrix
!!call GetMatSeq(n,n,Aii,PetAii,ierr)                 !! Aii
!!call GetMatSeq(nb,n,Agi,PetAgi,ierr)                !! Agi
!!call GetMatSeq(n,nb,Aig,PetAig,ierr)                !! Aig
!!call GetMatSeq(nb,nb,Agg,PetAgg,ierr)               !! Agg
!!call GetVecSeq(n,Fi,PetVeci,SolVeci,tempi,ierr)     !! Fi
!!call GetVecSeq(nb,Fg,PetVecb,SolVecb,tempb,ierr)    !! Fg
!
!!!!-------------------------------------------------------------------------------------------
!!! Parallel-Preconditioning effect
!!! Step 3 : Solve
!!out2 = Fi
!!call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,out2,(np-nb)*1,ierr)
!call PETScKSP(ksp,pc,PAii,PFi,SolVeci,ierr)
!!call VecGetValues(SolVeci, n, tempi, out2, ierr)
!
!!! Step 4 : Compute
!!call multiply(Agi,out2,Gi,nb*1,(np-nb)*1,1)
!!Gi = Fg - Gi
!call GetVecSeqDummy(nb,TempVecb,tempb,ierr)
!call MatMult(PAgi,SolVeci,TempVecb,ierr)     !! A(1) x(2) = b(3)
!ma = -1.0
!call VecAYPX(TempVecb,ma,PFg,ierr);        !! y = x + a*y
!call VecGetValues(TempVecb, nb, tempb, Gi, ierr)
!
!!! Step 5 : Gather
!call getubg(pid,nb,nbg,1,RGi,Gi)
!CALL MPI_REDUCE(RGi,rb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!! Step 6 : Scatter
!CALL MPI_BCAST(rb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call getub(pid,nb,nbg,1,rb_g,rb)
!
!!! Step 7 : Solve
!!Zb = rb
!!call dpotrs('L',nb*1,1,Minv,nb*1,Zb,nb*1,ierr)
!call GetVecSeq(nb,rb,Prb,PZb,tempb,ierr)
!!call GetMatSeq(nb,nb,Agg,PetAgg,ierr)
!call PETScKSP(ksp,pc,PAgg,Prb,PZb,ierr)
!call VecGetValues(PZb, nb, tempb, Zb, ierr)
!
!!! Step 8 : Gather
!call getubg(pid,nb,nbg,1,RZb,Zb)
!CALL MPI_REDUCE(RZb,Zb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!! Step 10 & 11 : Compute
!if (pid .eq. 0) Pb_g = Zb_g
!if (pid .eq. 0) rho_next = dot_product(rb_g,Zb_g)
!
!!!!-------------------------------------------------------------------------------------------
!!! Step 12 : Main For Loop for each iteration
!out2(:) = 0.0d0
!do i = 1,maxiter
!
!!! Parallel Matrix-Vector product
!!! Step 14 : Scatter
!CALL MPI_BCAST(Pb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call getub(pid,nb,nbg,1,Pb_g,Pb)
!
!!! Step 15 : Solve
!!call multiply(Aig,Pb,out2,(np-nb)*1,nb*1,1)
!call GetVecSeq(nb,Pb,PPb,TempVecb,tempb,ierr)
!call GetVecSeqDummy(n,Pout2,tempi,ierr)
!call MatMult(PAig,PPb,Pout2,ierr)
!
!!Ui = out2
!!call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,Ui,(np-nb)*1,ierr)
!!call GetVecSeq(n,out2,PetVeci,SolVeci,tempi,ierr)
!call PETScKSP(ksp,pc,PAii,Pout2,SolVeci,ierr)
!!call VecGetValues(SolVeci, n, tempi, Ui, ierr)
!
!!! Step 16 : Compute
!!call multiply(Agi,Ui,out2,nb*1,(np-nb)*1,1)
!call MatMult(PAgi,SolVeci,TempVecb,ierr)
!!call multiply(Agg,Pb,Qb,nb*1,nb*1,1)
!call GetVecSeqDummy(nb,PQb,tempb,ierr)
!call MatMult(PAgg,PPb,PQb,ierr)
!!Qb = Qb - out2
!call VecAXPY(PQb,ma,TempVecb,ierr)
!call VecGetValues(PQb, nb, tempb, Qb, ierr)
!
!!! Step 17 : Gather
!call getubg(pid,nb,nbg,1,RQb,Qb)
!CALL MPI_REDUCE(RQb,Qb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!!!-------------------------------------------------------------------------------------------
!!! Step 18, 19, 20 & 21 : Compute & Update
!if (pid .eq. 0) then
!rho_curr = rho_next
!alpha = rho_curr/dot_product(Qb_g,Pb_g)
!err = alpha*alpha*dot_product(Pb_g,Pb_g)/dot_product(Ub_g,Ub_g)
!Ub_g = Ub_g + alpha*Pb_g
!rb_g = rb_g - alpha*Qb_g
!print*, 'iteration # ', i, ', relative error of ', err
!!!print*, 'and sum of Ub of ', sum(Ub_g)
!end if
!
!!! Step 22 : Exit
!CALL MPI_BCAST(err,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!if (err .lt. tol) exit
!
!!!!-------------------------------------------------------------------------------------------
!!! Parallel-Preconditioning effect
!!! Step 23 : Scatter
!CALL MPI_BCAST(rb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call getub(pid,nb,nbg,1,rb_g,rb)
!
!!! Step 24 : Solve
!!Zb = rb
!!call dpotrs('L',nb*1,1,Minv,nb*1,Zb,nb*1,ierr)
!call GetVecSeq(nb,rb,Prb,PZb,tempb,ierr)
!call PETScKSP(ksp,pc,PAgg,Prb,PZb,ierr)
!call VecGetValues(PZb, nb, tempb, Zb, ierr)
!
!!! Step 25 : Gather
!call getubg(pid,nb,nbg,1,RZb,Zb)
!CALL MPI_REDUCE(RZb,Zb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!! Step 26, 27 & 28 : Compute & Update
!if (pid .eq. 0) then
!rho_next = dot_product(rb_g,Zb_g)
!beta = rho_next/rho_curr
!Pb_g = Zb_g + beta*Pb_g
!end if
!end do
!!! Step 32 : Output : Global interface solution vector
!
!!!!-------------------------------------------------------------------------------------------
!!! Step 33 : Scatter
!CALL MPI_BCAST(Ub_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call getub(pid,nb,nbg,1,Ub_g,Ub)
!
!!! Step 34 : Solve
!!call multiply(Aig,Ub,out2,(np-nb)*1,nb*1,1)
!call GetVecSeq(nb,Ub,PUb,TempVecb,tempb,ierr)
!call MatMult(PAig,PUb,Pout2,ierr)
!!Ui = Fi-out2
!!call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,Ui,(np-nb)*1,ierr)
!!    Fii = Fi-out2
!call VecAXPY(PFi,ma,Pout2,ierr)
!!    call VecGetValues(SolVecb, nb, tempb, Qb, ierr)
!!    call GetVecSeq(n,Fii,PetVeci,SolVeci,tempi,ierr)
!call PETScKSP(ksp,pc,PAii,PFi,SolVeci,ierr)
!call VecGetValues(SolVeci, n, tempi, Ui, ierr)
!
!
!!! Step 36 : Output : Local interface & interior solution vectors
!!!!----------------------------------------------------------------
!!!! PETSc-Finalize
!call VecDestroy(Prb,ierr)
!call VecDestroy(PZb,ierr)
!call VecDestroy(PUb,ierr)
!call VecDestroy(Prb,ierr)
!call VecDestroy(PQb,ierr)
!call VecDestroy(PPb,ierr)
!call VecDestroy(PFi,ierr)
!call VecDestroy(SolVeci,ierr)
!call VecDestroy(Pout2,ierr)
!call VecDestroy(TempVecb,ierr)
!call VecDestroy(PFg,ierr)
!call VecDestroy(SolVecb,ierr)
!Call MatDestroy(PAgg,ierr)
!Call MatDestroy(PAii,ierr)
!Call MatDestroy(PAgi,ierr)
!Call MatDestroy(PAig,ierr)
!Call KspDestroy(ksp,ierr)
!
!call PetscFinalize(ierr)
!
!END SUBROUTINE PETSc_detlpcgm


!
!!!***************************************************************************************
!!! The Preconditioned Conjugate Gradient Method (PCGM) : With Lumped Preconditioner
!!! Algorithm:2 from the report
!SUBROUTINE solve_detlpcgm(pid,nb,np,nbg,Aii,Aig,Agi,Agg,Fi,Fg,Ui,Ub,Ub_g,maxiter,tol)
!
!use mpi
!
!!! Variables Definition
!integer :: pid,nb,np,nbg,maxiter,ierr,i
!
!double precision :: Aii((np-nb)*1,(np-nb)*1),Aig((np-nb)*1,nb*1)
!double precision :: Agi(nb*1,(np-nb)*1),Agg(nb*1,nb*1)
!double precision :: Fi((np-nb)*1),Fg(nb*1),Ui((np-nb)*1),Ub(nb*1)
!double precision :: Ub_g(nbg*1),tol
!
!double precision :: rho_next,rho_curr, alpha, beta, err
!double precision :: out2((np-nb)*1)
!double precision :: Gi(nb*1),RGi(nbg*1),Zb(nb*1),Pb(nb*1)
!double precision :: rb_g(nbg*1),rb(nb*1),Minv(nb*1,nb*1)
!double precision :: RZb(nbg*1),Zb_g(nbg*1),Pb_g(nbg*1)
!double precision :: Qb(nb*1),RQb(nbg*1),Qb_g(nbg*1)
!
!Ub_g(:) = 0.0d0
!Minv = Agg
!
!!!!-------------------------------------------------------------------------------------------
!!! Cholesky Decomposition of As to solve x = inv(As)*b
!if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Aii (',(np-nb)*1,')'
!call dpotrf('L',(np-nb)*1,Aii,(np-nb)*1,ierr)
!if (ierr .ne. 0) print*, 'Error in factorizing Aii! Processor # ', pid
!
!if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Minv(',nb*1,')'
!call dpotrf('L',nb*1,Minv,nb*1,ierr)
!if (ierr .ne. 0) print*, 'Error in factorizing Minv! Processor # ', pid
!
!if (pid .eq. 0) print*, 'Initializing Deterministic-Lumped-PCGM...'
!
!!!!-------------------------------------------------------------------------------------------
!!! Parallel-Preconditioning effect
!!! Step 3 : Solve
!out2 = Fi
!call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,out2,(np-nb)*1,ierr)
!
!!! Step 4 : Compute
!call multiply(Agi,out2,Gi,nb*1,(np-nb)*1,1)
!Gi = Fg - Gi
!
!!! Step 5 : Gather
!call getubg(pid,nb,nbg,1,RGi,Gi)
!CALL MPI_REDUCE(RGi,rb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!! Step 6 : Scatter
!CALL MPI_BCAST(rb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call getub(pid,nb,nbg,1,rb_g,rb)
!
!!! Step 7 : Solve
!Zb = rb
!call dpotrs('L',nb*1,1,Minv,nb*1,Zb,nb*1,ierr)
!
!!! Step 8 : Gather
!call getubg(pid,nb,nbg,1,RZb,Zb)
!CALL MPI_REDUCE(RZb,Zb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!! Step 10 & 11 : Compute
!if (pid .eq. 0) Pb_g = Zb_g
!if (pid .eq. 0) rho_next = dot_product(rb_g,Zb_g)
!
!!!!-------------------------------------------------------------------------------------------
!!! Step 12 : Main For Loop for each iteration
!out2(:) = 0.0d0
!do i = 1,maxiter
!
!!! Parallel Matrix-Vector product
!!! Step 14 : Scatter
!CALL MPI_BCAST(Pb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call getub(pid,nb,nbg,1,Pb_g,Pb)
!
!!! Step 15 : Solve
!call multiply(Aig,Pb,out2,(np-nb)*1,nb*1,1)
!Ui = out2
!call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,Ui,(np-nb)*1,ierr)
!
!!! Step 16 : Compute
!call multiply(Agi,Ui,out2,nb*1,(np-nb)*1,1)
!call multiply(Agg,Pb,Qb,nb*1,nb*1,1)
!Qb = Qb - out2
!
!!! Step 17 : Gather
!call getubg(pid,nb,nbg,1,RQb,Qb)
!CALL MPI_REDUCE(RQb,Qb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!!!-------------------------------------------------------------------------------------------
!!! Step 18, 19, 20 & 21 : Compute & Update
!if (pid .eq. 0) then
!rho_curr = rho_next
!alpha = rho_curr/dot_product(Qb_g,Pb_g)
!err = alpha*alpha*dot_product(Pb_g,Pb_g)/dot_product(Ub_g,Ub_g)
!Ub_g = Ub_g + alpha*Pb_g
!rb_g = rb_g - alpha*Qb_g
!print*, 'iteration # ', i, ', relative error of ', err
!!!print*, 'and sum of Ub of ', sum(Ub_g)
!end if
!
!!! Step 22 : Exit
!CALL MPI_BCAST(err,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!if (err .lt. tol) exit
!
!!!!-------------------------------------------------------------------------------------------
!!! Parallel-Preconditioning effect
!!! Step 23 : Scatter
!CALL MPI_BCAST(rb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call getub(pid,nb,nbg,1,rb_g,rb)
!
!!! Step 24 : Solve
!Zb = rb
!call dpotrs('L',nb*1,1,Minv,nb*1,Zb,nb*1,ierr)
!
!!! Step 25 : Gather
!call getubg(pid,nb,nbg,1,RZb,Zb)
!CALL MPI_REDUCE(RZb,Zb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!
!!! Step 26, 27 & 28 : Compute & Update
!if (pid .eq. 0) then
!rho_next = dot_product(rb_g,Zb_g)
!beta = rho_next/rho_curr
!Pb_g = Zb_g + beta*Pb_g
!end if
!end do
!!! Step 32 : Output : Global interface solution vector
!
!!!!-------------------------------------------------------------------------------------------
!!! Step 33 : Scatter
!CALL MPI_BCAST(Ub_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
!call getub(pid,nb,nbg,1,Ub_g,Ub)
!
!!! Step 34 : Solve
!call multiply(Aig,Ub,out2,(np-nb)*1,nb*1,1)
!Ui = Fi-out2
!call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,Ui,(np-nb)*1,ierr)
!!! Step 36 : Output : Local interface & interior solution vectors
!
!END SUBROUTINE solve_detlpcgm
!



END MODULE PETScSolvers
!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



!!!*********************************************************
!!! Subroutine :
!SUBROUTINE PETScMatrix(PetMat,pg,eg,tg,npg,neg,ntg,dbounds,const_diff,ierr)
!
!#include <petsc/finclude/petscsys.h>
!#include <petsc/finclude/petscvec.h>
!#include <petsc/finclude/petscmat.h>
!
!Mat              PetMat
!PetscInt         n
!PetscErrorCode   ierr
!
!double precision :: const_diff
!double precision, dimension(2,2) :: dbounds
!double precision, dimension(2,npg) :: pg
!integer, dimension(3,ntg) :: tg
!integer, dimension(3,neg) :: eg
!integer :: npg, neg, ntg
!
!n=npg
!call MatCreate(PETSC_COMM_WORLD,PetMat,ierr)
!call MatSetFromOptions(PetMat,ierr)
!call MatSetSizes(PetMat,PETSC_DECIDE,PETSC_DECIDE,n,n,ierr)
!call MatSetUp(PetMat,ierr)
!
!call PETScAssembleADVmatrix(PetMat,pg,eg,tg,npg,neg,ntg,1,0.0d0,[0.0d0,0.0d0,0.0d0,0.0d0],&
![0.0d0,0.0d0,0.0d0,0.0d0],0.0d0,[0.0d0,0.0d0,0.0d0],dbounds,0,0)
!call PETScAssembleDIFmatrix(PetMat,pg,eg,tg,npg,neg,ntg,2,const_diff,[0.0d0,0.0d0,0.0d0,0.0d0],&
![0.0d0,0.0d0,0.0d0,0.0d0], 0.0d0,[0.0d0,0.0d0,0.0d0],dbounds,1,1)
!
!call MatAssemblyBegin(PetMat,MAT_FINAL_ASSEMBLY,ierr)
!call MatAssemblyEnd(PetMat,MAT_FINAL_ASSEMBLY,ierr)
!
!END SUBROUTINE PETScMatrix


