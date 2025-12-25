!! This MODULE is part of HPSFEM package : Ajit Desai : July 2015
!! Contains various solver for DDM with different Preconditioners 
!! Ajit Desai, 7/2015, Mohammad Khalil, 1/2012
!!---------------------------------------------------------------------------------------
! 
! Record of revisions:
!     Date            Programmer          Description of change
!  ==========         ==========          =====================
!  01/01/2013            MK               Original Code (lumped-preconditioned solver)
!  12/02/2014            AD               Weighted-lumped-preconditioned-CGM Solver added
!  15/02/2014            AD               OneLevel NaumannNaumann-PCGM Solver added
!  26/02/2014            AD               TwoLevel NaumannNaumann-PCGM Solver added
!  06/08/2014            AD               One & Two Level modified with CoarsePCGM & PMVP
!  07/08/2015            AD               Coarse Problem: LUMPED-PCGM subroutine added
!  07/08/2015            AD               FETI-DP with Dirichlet-PCGM Solver is added 
!!---------------------------------------------------------------------------------------

MODULE solvers

!! These modules contains all necesory subroutine 
use common
use myCommon

implicit none

contains

!!***************************************************************************************
!! The Direct Sub-structuring Method : 
!! Algorithm:1 from the report 
SUBROUTINE solve_direct(pid,nb,np,nbg,npceout,Aii,Aig,Agi,Agg,Fi,Fg,Ui,Ub,Ub_g)

   use mpi

   !! Variables Definition
   integer :: pid,nb,np,npceout,nbg, ierr
   double precision :: Aii((np-nb)*npceout,(np-nb)*npceout),Aig((np-nb)*npceout,nb*npceout)
   double precision :: Agi(nb*npceout,(np-nb)*npceout),Agg(nb*npceout,nb*npceout)
   double precision :: Fi((np-nb)*npceout),Fg(nb*npceout),Ui((np-nb)*npceout),Ub(nb*npceout)
   double precision :: out1((np-nb)*npceout,nb*npceout),out2((np-nb)*npceout),RGi(nbg*npceout)
   double precision :: Si(nb*npceout,nb*npceout), Gi(nb*npceout), Rmat(nb*npceout,nbg*npceout)
   double precision :: RSiR(nbg*npceout,nbg*npceout),S(nbg*npceout,nbg*npceout)
   double precision :: Ub_g(nbg*npceout),calG(nbg*npceout)

!!!-------------------------------------------------------------------------------------------
   !! Step 3: Solve
   if (pid .eq. 0) print*, '----------------------------------------'
   if (pid .eq. 0) print*, 'Initializing Deterministic-Direct-DDM...'
   if (pid .eq. 0) print*, '----------------------------------------'

   if (pid .eq. 0) print*, 'solving once, matrix of dimension ',(np-nb)*npceout
   call solve((np-nb)*npceout,nb*npceout,Aii,out1,Aig)
   
   !! Step 4: Compute   
   Si = Agg - matmul(Agi,out1)
   
   !! Step 5: Solve
   if (pid .eq. 0) print*, 'solving twice'
   call solve((np-nb)*npceout,1,Aii,out2,Fi)
   
   !! Step 6: Compute
   Gi = Fg - matmul(Agi,out2)

   !! Rs & Rs^T: matrix camputation 
   call create_r(pid,nb,nbg,npceout,Rmat)
   RSiR = matmul(transpose(Rmat),matmul(Si,Rmat))
   RGi = matmul(transpose(Rmat),Gi)
   
   !! Step 7 & 8: Gather  
   CALL MPI_REDUCE(RSiR,S,(nbg*npceout)*(nbg*npceout),MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
   CALL MPI_REDUCE(RGi,calG,nbg*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

   !! Step 10 : Solve
   if (pid .eq. 0) then
      print*, 'Su=g'
      call solve(nbg*npceout,1,S,Ub_g,calG)
      !call solve_woodbury(nbg*npceout,nbg*npceout/2,nbg*npceout-(nbg*npceout/2),S,Ub_g,calG)
   end if
   
   !! Step 12 : Solve
   CALL MPI_BCAST(Ub_g,nbg*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
   Ub = matmul(Rmat,Ub_g)  
   
   !! Step 13 : Solve
   if (pid .eq. 0) print*, 'solving thrice'
   call solve((np-nb)*npceout,1,Aii,Ui,Fi-matmul(Aig,Ub))

END SUBROUTINE solve_direct


!!***************************************************************************************
!! The Preconditioned Conjugate Gradient Method (PCGM) : With Lumped Preconditioner
!! Algorithm:2 from the report 
SUBROUTINE solve_detlpcgm(pid,nb,np,nbg,Aii,Aig,Agi,Agg,Fi,Fg,Ui,Ub,Ub_g,maxiter,tol)

   use mpi

   !! Variables Definition
   integer :: pid,nb,np,nbg,maxiter,ierr,i

   double precision :: Aii((np-nb)*1,(np-nb)*1),Aig((np-nb)*1,nb*1)
   double precision :: Agi(nb*1,(np-nb)*1),Agg(nb*1,nb*1)
   double precision :: Fi((np-nb)*1),Fg(nb*1),Ui((np-nb)*1),Ub(nb*1)
   double precision :: Ub_g(nbg*1),tol

   double precision :: rho_next,rho_curr, alpha, beta, err
   double precision :: out2((np-nb)*1)
   double precision :: Gi(nb*1),RGi(nbg*1),Zb(nb*1),Pb(nb*1)
   double precision :: rb_g(nbg*1),rb(nb*1),Minv(nb*1,nb*1)
   double precision :: RZb(nbg*1),Zb_g(nbg*1),Pb_g(nbg*1)
   double precision :: Qb(nb*1),RQb(nbg*1),Qb_g(nbg*1)

   Ub_g(:) = 0.0d0
   Minv = Agg

!!!-------------------------------------------------------------------------------------------
!! Cholesky Decomposition of As to solve x = inv(As)*b
    if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Aii (',(np-nb)*1,')'
    call dpotrf('L',(np-nb)*1,Aii,(np-nb)*1,ierr)
    if (ierr .ne. 0) print*, 'Error in factorizing Aii! Processor # ', pid

    if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Minv(',nb*1,')'
    call dpotrf('L',nb*1,Minv,nb*1,ierr)
    if (ierr .ne. 0) print*, 'Error in factorizing Minv! Processor # ', pid

    if (pid .eq. 0) print*, 'Initializing Deterministic-Lumped-PCGM...'

!!!-------------------------------------------------------------------------------------------
!! Parallel-Preconditioning effect
    !! Step 3 : Solve
    out2 = Fi
    call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,out2,(np-nb)*1,ierr)
    
    !! Step 4 : Compute 
    call multiply(Agi,out2,Gi,nb*1,(np-nb)*1,1)
    Gi = Fg - Gi
    
    !! Step 5 : Gather
    call getubg(pid,nb,nbg,1,RGi,Gi)
    CALL MPI_REDUCE(RGi,rb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
    
    !! Step 6 : Scatter
    CALL MPI_BCAST(rb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call getub(pid,nb,nbg,1,rb_g,rb)
    
    !! Step 7 : Solve
    Zb = rb
    call dpotrs('L',nb*1,1,Minv,nb*1,Zb,nb*1,ierr)
    
    !! Step 8 : Gather
    call getubg(pid,nb,nbg,1,RZb,Zb)
    CALL MPI_REDUCE(RZb,Zb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

    !! Step 10 & 11 : Compute
    if (pid .eq. 0) Pb_g = Zb_g
    if (pid .eq. 0) rho_next = dot_product(rb_g,Zb_g)

!!!-------------------------------------------------------------------------------------------
!! Step 12 : Main For Loop for each iteration
   out2(:) = 0.0d0
   do i = 1,maxiter
   
!! Parallel Matrix-Vector product
      !! Step 14 : Scatter  
      CALL MPI_BCAST(Pb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      call getub(pid,nb,nbg,1,Pb_g,Pb)

      !! Step 15 : Solve
      call multiply(Aig,Pb,out2,(np-nb)*1,nb*1,1)
      Ui = out2
      call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,Ui,(np-nb)*1,ierr)
      
      !! Step 16 : Compute
      call multiply(Agi,Ui,out2,nb*1,(np-nb)*1,1)
      call multiply(Agg,Pb,Qb,nb*1,nb*1,1)
      Qb = Qb - out2
      
      !! Step 17 : Gather
      call getubg(pid,nb,nbg,1,RQb,Qb)
      CALL MPI_REDUCE(RQb,Qb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

!!!-------------------------------------------------------------------------------------------
      !! Step 18, 19, 20 & 21 : Compute & Update
      if (pid .eq. 0) then
         rho_curr = rho_next
         alpha = rho_curr/dot_product(Qb_g,Pb_g)
         err = alpha*alpha*dot_product(Pb_g,Pb_g)/dot_product(Ub_g,Ub_g)
         Ub_g = Ub_g + alpha*Pb_g
         rb_g = rb_g - alpha*Qb_g
         print*, 'iteration # ', i, ', relative error of ', err
         !!print*, 'and sum of Ub of ', sum(Ub_g)
      end if
      
      !! Step 22 : Exit 
      CALL MPI_BCAST(err,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      if (err .lt. tol) exit

!!!-------------------------------------------------------------------------------------------
!! Parallel-Preconditioning effect
      !! Step 23 : Scatter
      CALL MPI_BCAST(rb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr) 
      call getub(pid,nb,nbg,1,rb_g,rb)
      
      !! Step 24 : Solve
      Zb = rb
      call dpotrs('L',nb*1,1,Minv,nb*1,Zb,nb*1,ierr)
      
      !! Step 25 : Gather
      call getubg(pid,nb,nbg,1,RZb,Zb)
      CALL MPI_REDUCE(RZb,Zb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
      
      !! Step 26, 27 & 28 : Compute & Update
      if (pid .eq. 0) then
         rho_next = dot_product(rb_g,Zb_g)
         beta = rho_next/rho_curr
         Pb_g = Zb_g + beta*Pb_g
      end if
   end do
   !! Step 32 : Output : Global interface solution vector

!!!-------------------------------------------------------------------------------------------
   !! Step 33 : Scatter
   CALL MPI_BCAST(Ub_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
   call getub(pid,nb,nbg,1,Ub_g,Ub)
   
   !! Step 34 : Solve
   call multiply(Aig,Ub,out2,(np-nb)*1,nb*1,1)
   Ui = Fi-out2
   call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,Ui,(np-nb)*1,ierr)
   !! Step 36 : Output : Local interface & interior solution vectors 

END SUBROUTINE solve_detlpcgm


!!***************************************************************************************
!! The Preconditioned Conjugate Gradient Method (PCGM) : With Weighted-Lumped Preconditioner
!! Algorithm:3 from the report 
SUBROUTINE solve_detwlpcgm(pid,nb,np,nbg,Aii,Aig,Agi,Agg,Fi,Fg,Ui,Ub,Ub_g,maxiter,tol)

   use mpi

   !! Variables Definition
   integer :: pid,nb,np,nbg,maxiter,ierr,i
   double precision :: Aii((np-nb)*1,(np-nb)*1),Aig((np-nb)*1,nb*1)
   double precision :: Agi(nb*1,(np-nb)*1),Agg(nb*1,nb*1)
   double precision :: Fi((np-nb)*1),Fg(nb*1),Ui((np-nb)*1),Ub(nb*1)
   double precision :: Ub_g(nbg*1), tol

   double precision :: rho_next,rho_curr, alpha, beta, err
   double precision :: Dmat(nb,nb),Minv(nb*1,nb*1),Zb(nb*1)
   double precision :: out2((np-nb)*1),RGi(nbg*1),Gi(nb*1)
   double precision :: rb_g(nbg*1),rb(nb*1),yb(nb*1),Utau(nb*1)
   double precision :: RZb(nbg*1),Zb_g(nbg*1),Pb_g(nbg*1)
   double precision :: Qb(nb*1),RQb(nbg*1),Qb_g(nbg*1),Pb(nb*1)


   Ub_g(:) = 0.0d0
   Minv = Agg

!!!-------------------------------------------------------------------------------------------
!! Cholesky Decomposition of As to solve x = inv(As)*b
    if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Aii (',(np-nb)*1,')'
    call dpotrf('L',(np-nb)*1,Aii,(np-nb)*1,ierr)
    if (ierr .ne. 0) print*, 'Error in factorizing Aii! Processor # ', pid

    if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Minv(',nb*1,')'
    call dpotrf('L',nb*1,Minv,nb*1,ierr)
    if (ierr .ne. 0) print*, 'Error in factorizing Minv! Processor # ', pid

    if (pid .eq. 0) print*, '--------------------------------------------------'
    if (pid .eq. 0) print*, 'Initializing Deterministic-Weighted-Lumped-PCGM...'
    if (pid .eq. 0) print*, '--------------------------------------------------'

!!!-------------------------------------------------------------------------------------------
!! Parallel-Preconditioning effect
    !! Step 3 : Solve
    out2 = Fi
    call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,out2,(np-nb)*1,ierr)

    !! Step 4 : Compute 
    call multiply(Agi,out2,Gi,nb*1,(np-nb)*1,1)
    Gi = Fg - Gi
    
    !! Step 5 : Gather 
    call getubg(pid,nb,nbg,1,RGi,Gi)
    CALL MPI_ALLREDUCE(RGi,rb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
    !CALL MPI_REDUCE(RGi,rb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
    !CALL MPI_BCAST(rb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)

    !! Step 6 : Scatter 
    call getub(pid,nb,nbg,1,rb_g,rb)
    
    !! Step 7 : Weighting
    call getBDM(pid, nb, Dmat)
    yb = matmul(Dmat,rb)
    
    !! Step 8 : Solve
    call dpotrs('L',nb*1,1,Minv,nb*1,yb,nb*1,ierr)
    
    !! Step 9 : Weighting
    Zb = matmul(Dmat,yb)            !Zb = rb
     
   !! Step 10 : Gather
   call getubg(pid,nb,nbg,1,RZb,Zb)
   CALL MPI_REDUCE(RZb,Zb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
   
   !! Step 12 & 13 : Compute
   if (pid .eq. 0) Pb_g = Zb_g
   if (pid .eq. 0) rho_next = dot_product(rb_g,Zb_g)

!!!-------------------------------------------------------------------------------------------
   out2(:) = 0.0d0
   do i = 1,maxiter

!! Parallel Matrix-Vector product
      !! Step 16 : Scatter 
      CALL MPI_BCAST(Pb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      call getub(pid,nb,nbg,1,Pb_g,Pb)
      
      !! Step 17 : Solve
      call multiply(Aig,Pb,out2,(np-nb)*1,nb*1,1)
      Ui = out2
      call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,Ui,(np-nb)*1,ierr)
      
      !! Step 18 : Compute
      call multiply(Agi,Ui,out2,nb*1,(np-nb)*1,1)
      call multiply(Agg,Pb,Qb,nb*1,nb*1,1)
      Qb = Qb - out2
      
      !! Step 19 : Gather 
      call getubg(pid,nb,nbg,1,RQb,Qb)
      CALL MPI_REDUCE(RQb,Qb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
      
      !! Step 20, 21 , 22 & 23 : Compute & Update
      if (pid .eq. 0) then
         rho_curr = rho_next
         alpha = rho_curr/dot_product(Qb_g,Pb_g)
         err = alpha*alpha*dot_product(Pb_g,Pb_g)/dot_product(Ub_g,Ub_g)
         Ub_g = Ub_g + alpha*Pb_g
         rb_g = rb_g - alpha*Qb_g
         print*, 'Main Iteration #',i , ', Relative error of',err
         !!print*, 'Sum of Ub of ', sum(Ub_g)
      end if

      !! Step 24 : Exit
      CALL MPI_BCAST(err,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      if (err .lt. tol) exit

!!!-------------------------------------------------------------------------------------------
!! Parallel-Preconditioning effect
      !! Step 25 : Scatter 
      CALL MPI_BCAST(rb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      call getub(pid,nb,nbg,1,rb_g,rb)
      
      !! Step 26 : Weighting
      call getBDM(pid, nb, Dmat)
      yb = matmul(Dmat,rb)
      
      !! Step 27 : Solve
      call dpotrs('L',nb*1,1,Minv,nb*1,yb,nb*1,ierr)
      
      !! Step 28 : Weighitng 
      Zb = matmul(Dmat,yb) 
      
      !! Step 29 : Gather 
      call getubg(pid,nb,nbg,1,RZb,Zb)
      CALL MPI_REDUCE(RZb,Zb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
      
      !! Step 30, 31 & 32 : Compute & Update 
      if (pid .eq. 0) then
         rho_next = dot_product(rb_g,Zb_g)
         beta = rho_next/rho_curr
         Pb_g = Zb_g + beta*Pb_g
      end if
   end do
   !! Step 35 : Output : Global interface solution vector

!!!-------------------------------------------------------------------------------------------
   !! Step 37 : Scatter
   CALL MPI_BCAST(Ub_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
   call getub(pid,nb,nbg,1,Ub_g,Ub)
   
   !! Step 38
   call multiply(Aig,Ub,out2,(np-nb)*1,nb*1,1)
   Ui = Fi-out2
   call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,Ui,(np-nb)*1,ierr)
   !! Step 40 : Output : Local interface & interior solution vectors

END SUBROUTINE solve_detwlpcgm


!!***************************************************************************************
!! The Preconditioned Conjugate Gradient Method (PCGM) : 
!! With One Level Neumann-Neumann Preconditioner
!! Algorithm:5 from the report 
SUBROUTINE solve_detnnpcgm(pid,nb,np,nbg,Aii,Aig,Agi,Agg,Fi,Fg,Ui,Ub,Ub_g,maxiter,tol)

    use mpi

    integer :: pid,nb,np,nbg,maxiter,ierr,i
    double precision :: tol
    double precision :: Aii((np-nb)*1,(np-nb)*1),Aig((np-nb)*1,nb*1)
    double precision :: Agi(nb*1,(np-nb)*1),Agg(nb*1,nb*1)
    double precision :: Fi((np-nb)*1),Fg(nb*1),Ui((np-nb)*1),Ub(nb*1)
    double precision :: Ub_g(nbg*1),Dmat(nb,nb)

    double precision :: rho_next,rho_curr, alpha, beta, err
    double precision :: out2((np-nb)*1),out12(np*1),Pb(nb*1)
    double precision :: Gi(nb*1),RGi(nbg*1),Utau(nb*1),Zb(nb*1)
    double precision :: rb_g(nbg*1),rb(nb*1),ybc(np*1),yb(nb*1)
    double precision :: RZb(nbg*1),Zb_g(nbg*1),Pb_g(nbg*1)
    double precision :: Qb(nb*1),RQb(nbg*1),Qb_g(nbg*1)
    double precision :: Amat(np*1,np*1),Minv(nb*1,nb*1)

!!-----------------------------------------------------------------------------------------------
!! To create Block Matrix Amat, used for Dirichlet & Naumann Solve 
    Amat(1:(np-nb),1:(np-nb)) = Aii
    Amat(1:(np-nb),(np-nb)+1:np) = Aig
    Amat((np-nb+1):np,1:(np-nb)) = Agi
    Amat((np-nb+1):np,(np-nb+1):np) = Agg

    !! Initiate Array
    Ub_g(:) = 0.0d0
    Minv = Agg

!!-----------------------------------------------------------------------------------------------
!! Cholesky Decomposition of As to solve x = inv(As)*b
    if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Aii (',(np-nb)*1,')'
    call dpotrf('L',(np-nb)*1,Aii,(np-nb)*1,ierr)
    if (ierr .ne. 0) print*, 'Error in factorizing Aii! Processor # ', pid

    if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Acc(',nb*1,')'
    call dpotrf('L',nb*1,Minv,nb*1,ierr)
    if (ierr .ne. 0) print*, 'Error in factorizing Minv! Processor # ', pid

    if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Amat(',np*1,')'
    call dpotrf('L',np*1,Amat,np*1,ierr)
    if (ierr .ne. 0) print*, 'Error in factorizing Amat! Processor # ', pid

    if (pid .eq. 0) print*, '------------------------------------------------------------'
    if (pid .eq. 0) print*, 'Initializing Deterministic-One-Level-Neumann-Neumann-PCGM...'
    if (pid .eq. 0) print*, '------------------------------------------------------------'

!!-----------------------------------------------------------------------------------------------
!! Initial Residual Calculation 
    !! Step 3 : Solve
    out2 = Fi
    call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,out2,(np-nb)*1,ierr)

    !! Step 4 : Compute 
    call multiply(Agi,out2,Gi,nb*1,(np-nb)*1,1)
    Gi = Fg - Gi

    !! Step 5 : Gather
    call getubg(pid,nb,nbg,1,RGi,Gi)
    CALL MPI_ALLREDUCE(RGi,rb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
    !! CALL MPI_REDUCE(RGi,rb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

!!!----------------------------------------------------------------------------------------
!! Parallel-Preconditioning effect
!! OneLevel Newmann-Newmann Precondtioner
    !! CALL MPI_BCAST(rb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)

    !! Step 6 : Scatter 
    call getub(pid,nb,nbg,1,rb_g,rb)

    !! Step 7 : Weighting 
    call getBDM(pid, nb, Dmat)
    yb = matmul(Dmat,rb)  

    !! Method #0
    !! Step 8 : Assign
    ybc(1:(np-nb)*1) = 0.0d0
    ybc(((np-nb)*1+1):np*1) = yb

    !! Step 9 : Solve
    out12 = ybc
    call dpotrs('L',np*1,1,Amat,np*1,out12,np*1,ierr)

    !! Step 10 : Extract
    Utau = out12(((np-nb)*1+1):np*1)

    !! Step 11 : Weighting 
    Zb = matmul(Dmat,Utau)

    ! Method #1
    !   out1 = Aig
    !   call dpotrs('L',(np-nb)*1,nb*1,Aii,(np-nb)*1,out1,(np-nb)*1,ierr)
    !   call multiply(Agi,out1,Si,nb*1,(np-nb)*1,nb*1)
    !   Si = Agg - Si
    ! Method #2 : Need to check
    !   call solve((np-nb)*1,nb*1,Aii,out1,Aig)
    !   Si = Agg - matmul(Agi,out1)
    !   call solve(nb*1,1,Si,Utau,yb)   !call dpotrs('L',nb*1,1,Si,nb*1,out2,nb*1,ierr) !we need'dportf(Si)'
    !   Zb = matmul(Dmat,Utau)          !call multiply(Agi,out2,Gi,nb*1,(np-nb)*1,1)

    !! Step 12 : Gather 
    call getubg(pid,nb,nbg,1,RZb,Zb)  
    CALL MPI_REDUCE(RZb,Zb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

!!!----------------------------------------------------------------------------------------
    !! Step 14 & 15 : Compute
    if (pid .eq. 0) Pb_g = Zb_g
    if (pid .eq. 0) rho_next = dot_product(rb_g,Zb_g)

    out2(:) = 0.0d0

    !! Step 16 : For Loop for iteration
    do i = 1,maxiter 

        !! Step 18 : Scatter
        CALL MPI_BCAST(Pb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        call getub(pid,nb,nbg,1,Pb_g,Pb)

        !! Step 19 : Compute & Solve 
        call multiply(Aig,Pb,out2,(np-nb)*1,nb*1,1)
        Ui = out2
        call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,Ui,(np-nb)*1,ierr)

        !! Step 20 : Compute 
        call multiply(Agi,Ui,out2,nb*1,(np-nb)*1,1)
        call multiply(Agg,Pb,Qb,nb*1,nb*1,1)
        Qb = Qb - out2

        !! Step 21 : Gather 
        call getubg(pid,nb,nbg,1,RQb,Qb)
        CALL MPI_REDUCE(RQb,Qb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

        !! Step 22, 23 , 24 & 25 : Compute & Update
        if (pid .eq. 0) then
        rho_curr = rho_next
        alpha = rho_curr/dot_product(Qb_g,Pb_g)
        err = alpha*alpha*dot_product(Pb_g,Pb_g)/dot_product(Ub_g,Ub_g)
        Ub_g = Ub_g + alpha*Pb_g
        rb_g = rb_g - alpha*Qb_g
        print*, 'Main Iteration # ', i, ', relative error of ', err
        !!print*, 'and sum of Ub of ', sum(Ub_g)
        end if
        CALL MPI_BCAST(err,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        if (err .lt. tol) exit    !! Step 26 : Exit 

!!!----------------------------------------------------------------------------------------
!! Parallel-Preconditioning effect : OneLevel Newmann-Newmann Precondtioner: AD
!! CALL MPI_BCAST(rb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)

        !! Step 27 : Scatter
        call getub(pid,nb,nbg,1,rb_g,rb)

        !! Step 28 : Weighting 
        call getBDM(pid, nb, Dmat)
        yb = matmul(Dmat,rb)                  

        ! Method #0
        !! Step 29 : Assign
        ybc(1:(np-nb)*1) = 0.0d0
        ybc(((np-nb)*1+1):np*1) = yb

        !! Step 30 : Solve 
        out12 = ybc
        call dpotrs('L',np*1,1,Amat,np*1,out12,np*1,ierr)

        !! Step 31 : Extract 
        Utau = out12(((np-nb)*1+1):np*1)

        !! Step 32 : Weighting 
        Zb = matmul(Dmat,Utau)

        ! Method #1
        !   out1 = Aig
        !   call dpotrs('L',(np-nb)*1,nb*1,Aii,(np-nb)*1,out1,(np-nb)*1,ierr)
        !   call multiply(Agi,out1,Si,nb*1,(np-nb)*1,nb*1)
        !   Si = Agg - Si
        ! Method #2 : Need to check
        !   call solve((np-nb)*1,nb*1,Aii,out1,Aig)
        !   Si = Agg - matmul(Agi,out1)
        !   call solve(nb*1,1,Si,Utau,yb)   !call dpotrs('L',nb*1,1,Si,nb*1,out2,nb*1,ierr) !we need'dportf(Si)'
        !   Zb = matmul(Dmat,Utau)          !call multiply(Agi,out2,Gi,nb*1,(np-nb)*1,1)

        !! Step 33 : Gather
        call getubg(pid,nb,nbg,1,RZb,Zb)
        CALL MPI_REDUCE(RZb,Zb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

!!!----------------------------------------------------------------------------------------
        !! Step 34, 35 & 36 : Compute & Update
        if (pid .eq. 0) then
        rho_next = dot_product(rb_g,Zb_g)
        beta = rho_next/rho_curr
        Pb_g = Zb_g + beta*Pb_g
        end if
    end do

!!-----------------------------------------------------------------------------------------------
    !! Step 40 : Scatter
    CALL MPI_BCAST(Ub_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)

    !! Step 41 : Compute & Solve 
    call getub(pid,nb,nbg,1,Ub_g,Ub)
    call multiply(Aig,Ub,out2,(np-nb)*1,nb*1,1)
    Ui = Fi-out2
    call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,Ui,(np-nb)*1,ierr)


END SUBROUTINE solve_detnnpcgm


!!***************************************************************************************
!! The Preconditioned Conjugate Gradient Method (PCGM) : 
!! With Two Level Neumann-Neumann Preconditioner : Neumann-Neumann with Coarse Grid 
!! Algorithm:5 from the report 

SUBROUTINE solve_detnncpcgm(pid,nb,np,nbg,nri,nci,nbgc,Aii,Aig,Agi,Agg,Air,Aic, &
                                Ari,Aci,Arr,Acc,Arc,Acr,Fi,Fg,Ui,Ub,Ub_g,tol)

    use mpi

    !! Variable Definitions
    integer :: maxiter = 100
    integer :: pid,nb,np,nbg,ierr,i,j,nci,nri,nbgc

    double precision :: Aii((np-nb)*1,(np-nb)*1),Aig((np-nb)*1,nb*1)
    double precision :: Agi(nb*1,(np-nb)*1),Agg(nb*1,nb*1)
    double precision :: Fi((np-nb)*1),Fg(nb*1),Ui((np-nb)*1),Ub(nb*1)
    double precision :: rho_next,rho_curr, alpha, beta, err,residual
    double precision :: Gi(nb*1),yb(nb*1),RGi(nbg*1),out2((np-nb)*1)

    double precision :: rb_g(nbg*1),rb(nb*1),Minv(nb*1,nb*1)
    double precision :: RZb(nbg*1),Zb_g(nbg*1),Pb_g(nbg*1),Pb(nb*1)
    double precision :: Qb(nb*1),RQb(nbg*1),Qb_g(nbg*1)

    double precision :: Air((np-nb)*1,(nb-nci)*1), Aic((np-nb)*1,nci*1)  !!*
    double precision :: Arr((nb-nci)*1,(nb-nci)*1), Acc(nci*1,nci*1)
    double precision :: Ari((nb-nci)*1,(np-nb)*1), Aci(nci*1,(np-nb)*1)
    double precision :: Arc((nb-nci)*1,nci*1), Acr(nci*1,(nb-nci)*1)

    double precision :: Dmat(nb*1,nb*1), RcSmat(nci*1,nb*1)
    double precision :: RrSmat(nri*1,nb*1), BcSmat(nci*1,nbgc*1)
    double precision :: BcSmatT(nbgc*1,nci*1),FrS(nri*1), FcS(nci*1)
    double precision :: RcSmatT(nb*1,nci*1), RrSmatT(nb*1,nri*1)

    double precision :: v1(nri*1), DcBc(nbgc*1), dcS(nci*1)
    double precision :: Dc(nbgc*1), Zc(nbgc*1), ZcS(nci*1)
    double precision :: v2(nri*1), ZrS(nri*1), Zr2(nb*1)
    double precision :: Zc2(nb*1), Zs(nb*1), ZsD(nb*1), out12((np-nci)*1)
    double precision :: Amat((np-nci)*1,(np-nci)*1), ybc((np-nci)*1)

    double precision :: u11((np-nb)*1),u12((np-nb)*1),u13(nri*1)
    double precision :: u14(nri*1), u23(nci*1), u24(nci*1)
    double precision :: Minc(nci*1,nci*1),Ub_g(nbg*1),tol
    double precision :: tolc = 1.0d-4

!!-----------------------------------------------------------------------------------------------
!! To create Block Matrix Amat, used for Dirichlet & Naumann Solve 
    Amat(1:(np-nb)*1,1:(np-nb)*1) = Aii
    Amat(1:(np-nb)*1,((np-nb)*1+1):(np-nci)*1) = Air
    Amat(((np-nb)*1+1):(np-nci)*1,1:(np-nb)*1) = Ari
    Amat(((np-nb)*1+1):(np-nci)*1,((np-nb)*1+1):(np-nci)*1) = Arr

!! Initiate Array    !!Minv = Agg
    Ub_g(:) = 0.0d0
    Minc = Acc

!!-----------------------------------------------------------------------------------------------
!! Cholesky Decomposition of As to solve x = inv(As)*b
    if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Aii (',(np-nb)*1,')'
    call dpotrf('L',(np-nb)*1,Aii,(np-nb)*1,ierr)
    if (ierr .ne. 0) print*, 'Error in factorizing Aii! Processor # ', pid

    if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Amat(',(np-nci)*1,')'
    call dpotrf('L',(np-nci)*1,Amat,(np-nci)*1,ierr)
    if (ierr .ne. 0) print*, 'Error in factorizing Amat! Processor # ', pid

    if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Acc(',nci*1,')'
    call dpotrf('L',nci*1,Minc,nci*1,ierr)
    if (ierr .ne. 0) print*, 'Error in factorizing Acc! Processor # ', pid

!!----------------------------------------------------------------------------------------------
    if (pid .eq. 0) print*, '------------------------------------------------------------'
    if (pid .eq. 0) print*, 'Initializing Deterministic-Two-Level-Neumann-Neumann-PCGM...'
    if (pid .eq. 0) print*, '------------------------------------------------------------'

    !! Step 3 : Solve
    out2 = Fi
    call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,out2,(np-nb)*1,ierr)

    !! Step 4 : Compute
    call multiply(Agi,out2,Gi,nb*1,(np-nb)*1,1)
    Gi = Fg - Gi

    !! Step 5 : Gather 
    call getubg(pid,nb,nbg,1,RGi,Gi)
    CALL MPI_ALLREDUCE(RGi,rb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
    !!CALL MPI_REDUCE(RGi,rb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

!!-----------------------------------------------------------------------------------------------
!! Uncomment this section for Residual Calculation !!!!!
!!-----------------------------------------------------------------------------------------------
    !if (pid .eq. 0) then
    !residual = SQRT(dot_product(rb_g,rb_g))
    !open (unit=7,file="residual.dat",action="write",status="replace")
    !print*,residual
    !write (7,*), residual
    !close (7)
    !end if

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
    call multiply(RrSmat,yb,FrS,nri*1,nb*1,1)   !FrS = matmul(RrSmat,yb) !error here
    call getRcS(pid, nb, nci, RcSmat)
    call multiply(RcSmat,yb,FcS,nci*1,nb*1,1)   !FcS = matmul(RcSmat,yb)

!!-----------------------------------------------------------------------------------------------
    !! Sub-Step 7 : Solve
    ybc(:) = 0.0d0
    ybc(((np-nb)*1+1):(np-nci)*1) = FrS
    out12 = ybc
    call dpotrs('L',(np-nci)*1,1,Amat,(np-nci)*1,out12,(np-nci)*1,ierr)
    v1 = out12(((np-nb)*1+1):(np-nci)*1)

    !!!------------------- Section3/Parallel MatrixVector Product ---------------------!!!
    !!! Scr*v1 = [Acr - (Aci *inv(Aii)*Air)]*v1
    !! Sub-Step 8 : Compute 
    call multiply(Air,v1,u11,(np-nb)*1,nri*1,1)
    u12 = u11
    call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,u12,(np-nb)*1,ierr)
    call multiply(Aci,u12,u23,nci*1,(np-nb)*1,1)
    call multiply(Acr,v1,u24,nci*1,nri*1,1)
    dcS = u24 - u23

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
    call solve_coarsepcgm(pid,nb,np,nci,nri,nbg,nbgc,1,BcSmat,BcSmatT,Aii,Acc, &
                          Aic,Air,Aci,Ari,Arc,Acr,Amat,Minc,Dc,Zc,tolc)

!!-----------------------------------------------------------------------------------------------
!! Sub-Step 14 : Scatter
    CALL MPI_BCAST(Zc,nbgc*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call multiply(BcSmat,Zc,ZcS,nci*1,nbgc*1,1)           !! ZcS = matmul(BcSmat,Zc)

!!!-------------------Section1/Parallel MatrixVector Product ---------------------!!!
!!! Src*ZcS = [Arc - (Ari *inv(Aii)*Air)]*ZcS
!! Sub-Step 15 : Compute 
    call multiply(Aic,ZcS,u11,(np-nb)*1,nci*1,1)
    u12 = u11
    call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,u12,(np-nb)*1,ierr)
    call multiply(Ari,u12,u13,nri*1,(np-nb)*1,1)
    call multiply(Arc,ZcS,u14,nri*1,nci*1,1)
    v2 = u14 - u13

    !! Sub-Step 16 : Update
    v2 = FrS - v2

!!-----------------------------------------------------------------------------------------------
!!! Solving Naumann-Naumann Problem: solve(nri*1,1,Srr,ZrS,v2)
!!-----------------------------------------------------------------------------------------------
    !! Sub-Step 17 : Solve
    ybc(((np-nb)*1+1):(np-nci)*1) = v2
    out12 = ybc
    call dpotrs('L',(np-nci)*1,1,Amat,(np-nci)*1,out12,(np-nci)*1,ierr)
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
!!-----------------------------------------------------------------------------------------------
    !! Step 8 : Compute
    if (pid .eq. 0) Pb_g = Zb_g
    if (pid .eq. 0) rho_next = dot_product(rb_g,Zb_g)

!!-----------------------------------------------------------------------------------------------
!! Step 10 : For loop : Main Coarse iterations
    out2(:) = 0.0d0
    do i = 1,maxiter

        !! Step 12 : Scatter
        CALL MPI_BCAST(Pb_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        call getub(pid,nb,nbg,1,Pb_g,Pb)

        !! Step 13 : Solve 
        call multiply(Aig,Pb,out2,(np-nb)*1,nb*1,1)
        Ui = out2
        call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,Ui,(np-nb)*1,ierr)

        !! Step 14 : Compute 
        call multiply(Agi,Ui,out2,nb*1,(np-nb)*1,1)
        call multiply(Agg,Pb,Qb,nb*1,nb*1,1)
        Qb = Qb - out2

        !! Step 15 : Gather 
        call getubg(pid,nb,nbg,1,RQb,Qb)
        CALL MPI_REDUCE(RQb,Qb_g,nbg*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

        !! Step 16, 17, 18 & 19 : Compute & Update 
        if (pid .eq. 0) then
        rho_curr = rho_next
        alpha = rho_curr/dot_product(Qb_g,Pb_g)
        err = alpha*alpha*dot_product(Pb_g,Pb_g)/dot_product(Ub_g,Ub_g)
        Ub_g = Ub_g + alpha*Pb_g
        rb_g = rb_g - alpha*Qb_g

!!-----------------------------------------------------------------------------------------------
!!  Uncomment this section for Residual Calculation !!!!!
!!-----------------------------------------------------------------------------------------------
        !residual = SQRT(dot_product(rb_g,rb_g))
        !print*,residual
        !open(unit=7,file="residual.dat", position="append", status='old')
        !write (7,*), residual
        !close (7)

!!-----------------------------------------------------------------------------------------------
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
        !! ybc(:) = 0.0d0
        ybc(((np-nb)*1+1):(np-nci)*1) = FrS
        out12 = ybc
        call dpotrs('L',(np-nci)*1,1,Amat,(np-nci)*1,out12,(np-nci)*1,ierr)
        v1 = out12(((np-nb)*1+1):(np-nci)*1)

        !!!------------------- Section3/Parallel MatrixVector Product ---------------------!!!
        !!! Scr*v1 = [Acr - (Aci *inv(Aii)*Air)]*v1
        !! Sub-Step 8 : Compute 
        call multiply(Air,v1,u11,(np-nb)*1,nri*1,1)
        u12 = u11
        call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,u12,(np-nb)*1,ierr)
        call multiply(Aci,u12,u23,nci*1,(np-nb)*1,1)
        call multiply(Acr,v1,u24,nci*1,nri*1,1)
        dcS = u24 - u23

        !! Sub-Step 9 : Update 
        dcS = FcS - dcS

        !! Sub-Step 10 : Gather
        call multiply(BcSmatT,dcS,DcBc,nbgc*1,nci*1,1)        !! to make Ro = 0 use DcBc(:) = 0.0d0
        CALL MPI_ALLREDUCE(DcBc,Dc,nbgc*1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
        !!CALL MPI_REDUCE(DcBc,Dc,nbgc*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

!!-----------------------------------------------------------------------------------------------
!! Sub-Step 12 : Coarse Problem: LUMPED-PCGM : Algorithm 9 from the report
!!-----------------------------------------------------------------------------------------------
        call solve_coarsepcgm(pid,nb,np,nci,nri,nbg,nbgc,1,BcSmat,BcSmatT,Aii,Acc, &
                              Aic,Air,Aci,Ari,Arc,Acr,Amat,Minc,Dc,Zc,tolc)

!!-----------------------------------------------------------------------------------------------
        !! Sub-Step 14 : Scatter
        CALL MPI_BCAST(Zc,nbgc*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        call multiply(BcSmat,Zc,ZcS,nci*1,nbgc*1,1)           !! ZcS = matmul(BcSmat,Zc)

        !!!-------------------Section1/Parallel MatrixVector Product ---------------------!!!
        !!! Src*ZcS = [Arc - (Ari *inv(Aii)*Air)]*ZcS
        !! Sub-Step 15 : Compute
        call multiply(Aic,ZcS,u11,(np-nb)*1,nci*1,1)
        u12 = u11
        call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,u12,(np-nb)*1,ierr)
        call multiply(Ari,u12,u13,nri*1,(np-nb)*1,1)
        call multiply(Arc,ZcS,u14,nri*1,nci*1,1)
        v2 = u14 - u13

        !! Sub-Step 16 : Update
        v2 = FrS - v2

!!-----------------------------------------------------------------------------------------------
!!-----------------------------------------------------------------------------------------------
        !! Sub-Step 17 : Solve
        ybc(((np-nb)*1+1):(np-nci)*1) = v2
        out12 = ybc
        call dpotrs('L',(np-nci)*1,1,Amat,(np-nci)*1,out12,(np-nci)*1,ierr)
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
!!-----------------------------------------------------------------------------------------------
!!!-----------------------------------------------------------------------------------------------

    !! Step 28 : Scatter
    CALL MPI_BCAST(Ub_g,nbg*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call getub(pid,nb,nbg,1,Ub_g,Ub)

    !! Step 29 : Compute & Solve 
    call multiply(Aig,Ub,out2,(np-nb)*1,nb*1,1)
    Ui = Fi-out2
    call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,Ui,(np-nb)*1,ierr)


END SUBROUTINE solve_detnncpcgm
!!!-----------------------------------------------------------------------------------------------


!!***************************************************************************************
!! The FETI-DP Procedure with Dirichalet-PCGM Solver
!! Algorithm : 9 from the report
SUBROUTINE solve_detfetidp(pid,nb,np,nbg,nri,nci,nbgc,nbgr,Aii,Agg,Air,Aic,Ari,Aci,&
                           Arr,Acc,Arc,Acr,Fi,Fg,Fr,Fc,UiS,UrS,Uc)

    use mpi

    !! Variable Definitions
    integer :: maxiter = 100
    integer :: npceout = 1                    !! Deterministic
    integer :: i, j, ierr, nb, np, nbg, pid
    integer :: nci, nri, nbgc, nbgr
    double precision :: alpha, beta, err, rho_next, rho_curr, residual
    double precision :: alphac, betac, errc, rho_nextc, rho_currc
    double precision :: tol = 1.0d-9          !! Main PCGM
    double precision :: tolc = 1.0d-7         !! Coarse PCGM

    double precision :: Aii((np-nb)*1,(np-nb)*1),Agg(nb*1,nb*1),Amat((np-nci)*1,(np-nci)*1)
    double precision :: Air((np-nb),(nb-nci)),Aic((np-nb),nci),Arr((nb-nci),(nb-nci)),Acc(nci,nci)
    double precision :: Ari((nb-nci),(np-nb)),Aci(nci,(np-nb)),Arc((nb-nci),nci),Acr(nci,(nb-nci))
    double precision :: BcSmat(nci,nbgc), BcSmatT(nbgc,nci), BrSmat(nbgr,nri), BrSmatT(nri,nbgr)
    double precision :: Dc(nbgc*1), Dr(nbgr*1), DrS2(nbgr*1), Dr2(nbgr*1), dcS2(nci*1)
    double precision :: DrSmat(nri,nri), DcBc(nbgc*1,1),DrBr(nbgr*1),Dcc(nbgc*1),dcS(nci*1)
    double precision :: DcR(nci*1), DcR1(nri*1),DcR2(nri*1),DcR3(nri*1),DcR4(nri*1)

    double precision :: Fi((np-nb)*1), Fg(nb*1), Fc(nci*1), Fr(nri*1)
    double precision :: Fcc(nbgc*1,nbgc*1), Frc(nbgr*1,nbgc*1), Fcr(nbgc*1,nbgr*1)
    double precision :: Gr(nri*1), Gc(nci*1), Minc(nci*1,nci*1)
    double precision :: out2((np-nb)*1),out12((np-nci)*1),out13(nci*1),out3c((np-nci)*1)
    double precision :: Pb_g(nbgr*1), Pb(nri*1), Pb_gc(nbgc*1)
    double precision :: Qbr(nri*1), Qbr2(nri*1),Qb_g(nbgr*1),Qbrc(nci*1),Qb_gc(nbgc*1)
    double precision :: RGi(nbg*1), RZbr(nbgr*1), rb_g(nbgr*1), rb(nri*1), rbs(nri*1)
    double precision :: RZbc(nbgc*1), rhsR2(nri*1),rhsC3(nci*1), rhsC4(nci*1)
    double precision :: RQbr(nbgr*1), RQbc(nbgc*1), rhsR(nri*1), rhsC(nci*1)
    double precision :: Srr(nri*1,nri*1),Scr(nci*1,nri*1),Scc(nci*1,nci*1),Src(nri*1,nci*1)

    double precision :: Ub_g(nbgr*1),Uc(nbgc*1),Ur(nri*1),Ui((np-nb)*1),Ucc(nci*1),Ubot2(nri*1)
    double precision :: Ubot(nri*1),Utop((np-nb)*1), UiUr((np-nci)*1), u22((np-nci)*1),u15(nri*1)
    double precision :: u11((np-nb)*1),u12((np-nb)*1),u13(nri*1),u14(nri*1),u23(nci*1),u24(nci*1)
    double precision :: Vs1(nri*1), Vs2(nci*1), V2S(nbgc*1), V2(nbgc*1), V3(nbgc*1)
    double precision :: Vs3(nci*1), Vs4(nri*1), Vs5(nri*1), Vc2(nbgc*1), ybc((np-nci)*1)
    double precision :: Zb_g(nbgr*1), ZsDr(nri*1,1), Zc(nbgc*1), ZcS(nci*1), Zs(nb*1,1)
    double precision :: Zr2(nb*1,1), Zc2(nb*1,1), ZsD(nb*1,1), ZrS(nri*1), Zb_gc(nbgc*1)
    double precision :: UrS(nri*1), UiS((np-nb)*1),UcS(nci*1)
    double precision :: UbgS(nbg*1),Ubg(nbg*1),Ub(nb*1)

!!-----------------------------------------------------------------------------------------------
!! To create Block Matrix Amat, used for Dirichlet & Naumann Solve
    Amat(1:(np-nb)*1,1:(np-nb)*1) = Aii
    Amat(1:(np-nb)*1,((np-nb)*1+1):(np-nci)*1) = Air
    Amat(((np-nb)*1+1):(np-nci)*1,1:(np-nb)*1) = Ari
    Amat(((np-nb)*1+1):(np-nci)*1,((np-nb)*1+1):(np-nci)*1) = Arr
    !Aii =  Amat(1:(np-nb),1:(np-nb))
    !Air  = Amat(1:(np-nb),(np-nb)+1:(np-nci))
    !Ari  = Amat((np-nb)+1:(np-nci),1:(np-nb))
    !Arr  = Amat((np-nb)+1:(np-nci),(np-nb)+1:(np-nci))

!! Initiate Array    !!Minv = Agg
    Ub_g(:) = 0.0d0
    Minc = Acc

!!-----------------------------------------------------------------------------------------------
!! Cholesky Decomposition of As to solve x = inv(As)*b
    if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Aii (',(np-nb)*1,')'
    call dpotrf('L',(np-nb)*1,Aii,(np-nb)*1,ierr)
    if (ierr .ne. 0) print*, 'Error in factorizing Aii! Processor # ', pid

    if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Amat(',(np-nci)*1,')'
    call dpotrf('L',(np-nci)*1,Amat,(np-nci)*1,ierr)
    if (ierr .ne. 0) print*, 'Error in factorizing Amat! Processor # ', pid

    if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Acc(',nci*1,')'
    call dpotrf('L',(nb-nri)*1,Minc,(nb-nri)*1,ierr)
    if (ierr .ne. 0) print*, 'Error in factorizing Acc! Processor # ', pid


!!----------------------------------------------------------------------------------------------
    if (pid .eq. 0) print*, '--------------------------------------------'
    if (pid .eq. 0) print*, 'Initializing Deterministic-FETI-DP Solver...'
    if (pid .eq. 0) print*, '--------------------------------------------'
    call getBrS(pid, nri, nbgr, BrSmatT)
    BrSmat = TRANSPOSE(BrSmatT)
    call getBcS(pid, nci, nbgc, BcSmat)
    BcSmatT = TRANSPOSE(BcSmat)

!!!----------------------------------------------------------------------------------------------
!!! Construct RHS Part-1 : Dc = SUM_1^ns[BcS'(Gc - Scr*inv(Srr)*Gr)]
!!!----------------------------------------------------------------------------------------------
    !! STEP 3 : Solve
    out2 = Fi
    call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,out2,(np-nb)*1,ierr)
    call multiply(Ari,out2,Gr,nri*1,(np-nb)*1,1)

    !! STEP 4 & 7 : Compute
    Gr = Fr - Gr
    call multiply(Aci,out2,Gc,nci*1,(np-nb)*1,1)
    Gc = Fc - Gc

    !! STEP 5 : Solve
    !!!-------------------inv(Srr)*rhs---------------------!!!
    ybc(:) = 0.0d0
    ybc(((np-nb)*1+1):(np-nci)*1) = Gr
    out12 = ybc
    call dpotrs('L',(np-nci)*1,1,Amat,(np-nci)*1,out12,(np-nci)*1,ierr)
    rhsR = out12(((np-nb)*1+1):(np-nci)*1)

    !! STEP 6 : Solve
    !!!------------------- Scr*rhs---------------------!!!
    !!! Scr*v1 = [Acr - (Aci *inv(Aii)*Air)]*v1
    call multiply(Air,rhsR,u11,(np-nb)*1,nri*1,1)
    u12 = u11
    call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,u12,(np-nb)*1,ierr)
    call multiply(Aci,u12,u23,nci*1,(np-nb)*1,1)
    call multiply(Acr,rhsR,u24,nci*1,nri*1,1)
    rhsC = u24 - u23

    !! STEP 8 : Update
    dcS = Gc - rhsC

    !! STEP 9 & 17 : Gather
    call multiply(BcSmatT,dcS,DcBc,nbgc*1,nci*1,1)
    call multiply(BrSmat,rhsR,DrBr,nbgr*1,nri*1,1)
    CALL MPI_ALLREDUCE(DcBc,Dc,nbgc*1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
    CALL MPI_REDUCE(DrBr,Dr,nbgr*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

    if (pid .eq. 0) then
    Dcc = Dc
    end if

!!!----------------------------------------------------------------------------------------------
!!! STEP 11: Solve RHS Coarse Problem: LUMPED-PCGM : Algorithm 9 from the report : Fcc Zc = Dc
!!!----------------------------------------------------------------------------------------------
    if (pid .eq. 0) print*, 'RHS CoarseProblem Initiated...'
    call solve_coarsepcgm(pid,nb,np,nci,nri,nbg,nbgc,1,BcSmat,BcSmatT,Aii,Acc, &
                          Aic,Air,Aci,Ari,Arc,Acr,Amat,Minc,Dc,Zc,tolc)

!!!----------------------------------------------------------------------------------------------
!!! Construct RHS Part-2 : Frc*Zc =  Frc = SUM_1^ns[BrS(inv(Srr)*Src)BcS]*Zc
!!!----------------------------------------------------------------------------------------------
    !! STEP 13 : Scatter
    CALL MPI_BCAST(Zc,nbgc*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call multiply(BcSmat,Zc,ZcS,nci*1,nbgc*1,1)

    !! STEP 14 : Compute
    !!!-------------------Src*rhs--------------------------!!!
    !!! Src*v1 = [Arc - (Ari *inv(Aii)*Aic)]*v1
    call multiply(Aic,ZcS,u11,(np-nb)*1,nci*1,1)
    u12 = u11
    call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,u12,(np-nb)*1,ierr)
    call multiply(Ari,u12,u13,nri*1,(np-nb)*1,1)
    call multiply(Arc,ZcS,u14,nri*1,nci*1,1)
    rhsR = u14 - u13

    !! STEP 15 : Solve
    !!!-------------------inv(Srr)*rhs---------------------!!!
    u22(:) = 0.0d0
    u22(((np-nb)*1+1):(np-nci)*1)=rhsR
    out3c = u22
    call dpotrs('L',(np-nci)*1,1,Amat,(np-nci)*1,out3c,(np-nci)*1,ierr)
    rhsR2 = out3c(((np-nb)*1+1):(np-nci)*1)

    !! STEP 16 : Gather
    call multiply(BrSmat,rhsR2,DrS2,nbgr*1,nri*1,1)
    CALL MPI_REDUCE(DrS2,Dr2,nbgr*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

    !! STEP 18 : Update
    if (pid .eq. 0)  then
    rb_g = Dr - Dr2
    end if

!!!----------------------------------------------------------------------------------------------
!!! STEP 20: Preconditioning : Z0 = inv(M_d) R0  =  M^-1 = SUM_1^ns[BrS*DrS (Srr) DrS BrS^T]
!!!----------------------------------------------------------------------------------------------
    !! STEP 21 : Scatter
    CALL MPI_BCAST(rb_g,nbgr*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call getDrS(pid, nbgr, nri, DrSmat)
    call multiply(BrSmatT,rb_g,rb,nri*1,nbgr*1,1)

    !! STEP 22 : Weighting
    call multiply(DrSmat,rb,rbs,nri*1,nri*1,1)

    !! STEP 23 : Compute
    !!!-------------------Srr*rhs------------------------!!!
    !!! Srr*v1 = [Arr - (Ari *inv(Aii)*Air)]*v1
    call multiply(Air,rbs,u11,(np-nb)*1,nri*1,1)
    u12 = u11
    call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,u12,(np-nb)*1,ierr)
    call multiply(Ari,u12,u13,nri*1,(np-nb)*1,1)
    call multiply(Arr,rbs,u14,nri*1,nri*1,1)
    rhsR = u14 - u13

    !! STEP 24 & 25 : Gather
    call multiply(DrSmat,rhsR,ZsDr,nri*1,nri*1,1)
    call multiply(BrSmat,ZsDr,RZbr,nbgr*1,nri*1,1)
    CALL MPI_REDUCE(RZbr,Zb_g,nbgr*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

!!--------------------------------------------------------------------------------------
    !! STEP 27 & 28 : Compute
    if (pid .eq. 0) Pb_g = Zb_g
    if (pid .eq. 0) rho_next = dot_product(rb_g,Zb_g)

!!!----------------------------------------------------------------------------------------------
!!! STEP 29 : Main Iteration Start
!!!----------------------------------------------------------------------------------------------
    Ub_g(:) = 0.0d0
    do i = 1,maxiter
        !! STEP 31 : Scatter
        CALL MPI_BCAST(Pb_g,nbgr*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        call multiply(BrSmatT,Pb_g,Pb,nri*1,nbgr*1,1)

        !! STEP 32 : Solve
        !!!-------------------inv(Srr)*rhsR---------------------!!!
        u22(:) = 0.0d0
        u22(((np-nb)*1+1):(np-nci)*1)=Pb          !u1
        out3c = u22
        call dpotrs('L',(np-nci)*1,1,Amat,(np-nci)*1,out3c,(np-nci)*1,ierr)
        Vs1 = out3c(((np-nb)*1+1):(np-nci)*1)     !u2

        !! STEP 33 : Compute
        !!!--------------------- Scr*rhs -----------------------!!!
        call multiply(Air,Vs1,u11,(np-nb)*1,nri*1,1)
        u12 = u11
        call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,u12,(np-nb)*1,ierr)
        call multiply(Aci,u12,u23,nci*1,(np-nb)*1,1)
        call multiply(Acr,Vs1,u24,nci*1,nri*1,1)
        Vs2 = u24 - u23

        !! STEP 34 : Gather
        call multiply(BcSmatT,Vs2,V2S,nbgc*1,nci*1,1)
        CALL MPI_ALLREDUCE(V2S,V2,nbgc*1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)

!!!----------------------------------------------------------------------------------------------
!!! STEP 36 : Solve LHS Coarse Problem: LUMPED-PCGM : Algorithm 9 from the report : Fcc V3 = V2
!!!----------------------------------------------------------------------------------------------
        if (pid .eq. 0) print*, 'LHS CoarseProblem Initiated...'
        call solve_coarsepcgm(pid,nb,np,nci,nri,nbg,nbgc,1,BcSmat,BcSmatT,Aii,Acc, &
                              Aic,Air,Aci,Ari,Arc,Acr,Amat,Minc,V2,V3,tolc)

        !!----------------------------------------------------------------------------------------------
        !! STEP 38 : Scatter
        CALL MPI_BCAST(V3,nbgc*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        CALL multiply(BcSmat,V3,Vs3,nci*1,nbgc*1,1)

        !! STEP 39 : Compute
        !!!--------------------- Src*v1 -----------------------!!!
        call multiply(Aic,Vs3,u11,(np-nb)*1,nci*1,1)
        u12 = u11
        call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,u12,(np-nb)*1,ierr)
        call multiply(Ari,u12,u13,nri*1,(np-nb)*1,1)
        call multiply(Arc,Vs3,u14,nri*1,nci*1,1)
        Vs4 = u14 - u13

        !! STEP 40 : Update
        Vs5 = Pb + Vs4

        !! STEP 41 : Solve
        !!!-------------------inv(Srr)*rhsR---------------------!!!
        u22(:) = 0.0d0
        u22(((np-nb)*1+1):(np-nci)*1)=Vs5          !u1
        out3c = u22
        call dpotrs('L',(np-nci)*1,1,Amat,(np-nci)*1,out3c,(np-nci)*1,ierr)
        Qbr2 = out3c(((np-nb)*1+1):(np-nci)*1)     !u2

        !! STEP 42 : Gather
        call multiply(BrSmat,Qbr2,RQbr,nbgr*1,nri*1,1)
        CALL MPI_REDUCE(RQbr,Qb_g,nbgr*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

!!----------------------------------------------------------------------------------------------
        !! STEP 44, 45, 46 & 47 : Compute & Update
        if (pid .eq. 0) then
        rho_curr = rho_next
        alpha = rho_curr/dot_product(Qb_g,Pb_g)
        err = alpha*alpha*dot_product(Pb_g,Pb_g)/dot_product(Ub_g,Ub_g)
        Ub_g = Ub_g + alpha*Pb_g
        rb_g = rb_g - alpha*Qb_g

        print*, '----------------'
        print*, 'Main Iteration #',i, ', relative error of ',err
        print*, '----------------'

        !!print*, 'Sum of Ub of ', sum(Ub_g)
        end if

        !! STEP 48 : Exit if converged
        CALL MPI_BCAST(err,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        if (err .lt. tol) exit

!!!----------------------------------------------------------------------------------------------
!!! STEP 49: Preconditioning : Zi = inv(M_d) Ri  =  M^-1 = SUM_1^ns[BrS DrS (Srr) DrS BrS^T]
!!!----------------------------------------------------------------------------------------------
        !! STEP 50 : Scatter
        CALL MPI_BCAST(rb_g,nbgr*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        call multiply(BrSmatT,rb_g,rb,nri*1,nbgr*1,1)
        !! STEP 51 : Weighting
        call multiply(DrSmat,rb,rbs,nri*1,nri*1,1)

        !! STEP 52 : Compute
        !!!--------------------- Srr*rhsR ---------------------!!!
        call multiply(Air,rbs,u11,(np-nb)*1,nri*1,1)
        u12 = u11
        call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,u12,(np-nb)*1,ierr)
        call multiply(Ari,u12,u13,nri*1,(np-nb)*1,1)
        call multiply(Arr,rbs,u14,nri*1,nri*1,1)
        rhsR = u14 - u13

        !! STEP 53 & 54 : Gather
        call multiply(DrSmat,rhsR,ZsDr,nri*1,nri*1,1)
        call multiply(BrSmat,ZsDr,RZbr,nbgr*1,nri*1,1)
        CALL MPI_REDUCE(RZbr,Zb_g,nbgr*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

        !!!----------------------------------------------------------------------------------------------
        if (pid .eq. 0) then
        rho_next = dot_product(rb_g,Zb_g)
        beta = rho_next/rho_curr
        Pb_g = Zb_g + beta*Pb_g
        end if
    end do
    !! STEP 59 : Main Iteration End

!!!-----------------------------------------------------------------------------------------------
!! STEP 60 : Solve for Uc = inv(Fcc)*(Dc + Fcr*Ub_g) = inv(Fcc)*Dcc
!!!-----------------------------------------------------------------------------------------------
    !! Construct RHS of the coarse problem : Dcc = Dc + Fcr*Ub_g
    CALL MPI_BCAST(Ub_g,nbgr*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call multiply(BrSmatT,Ub_g,Pb,nri*1,nbgr*1,1)

    !!!-------------------inv(Srr)*rhsR---------------------!!!
    u22(:) = 0.0d0
    u22(((np-nb)*1+1):(np-nci)*1)=Pb
    out3c = u22
    call dpotrs('L',(np-nci)*1,1,Amat,(np-nci)*1,out3c,(np-nci)*1,ierr)
    Vs1 = out3c(((np-nb)*1+1):(np-nci)*1)

    !!!--------------------- Scr*rhsR ----------------------!!!
    call multiply(Air,Vs1,u11,(np-nb)*1,nri*1,1)
    u12 = u11
    call dpotrs('L',(np-nb)*1,1,Aii,(np-nb)*1,u12,(np-nb)*1,ierr)
    call multiply(Aci,u12,u23,nci*1,(np-nb)*1,1)
    call multiply(Acr,Vs1,u24,nci*1,nri*1,1)
    Vs2 = u24 - u23

    call multiply(BcSmatT,Vs2,V2S,nbgc*1,nci*1,1)
    CALL MPI_REDUCE(V2S,Vc2,nbgc*1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

    if (pid .eq. 0) then
    Dcc = Dcc + Vc2
    endif

    if (pid .eq. 0) print*, 'CoarseProblem to find Uc is initiated...'
    CALL MPI_BCAST(Dcc,nbgc*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)

!!!-----------------------------------------------------------------------------------------------
!!! Coarse Problem To Find Uc : LUMPED-PCGM : Algorithm 9 from the report : Fcc Uc = Dcc
!!!-----------------------------------------------------------------------------------------------
    call solve_coarsepcgm(pid,nb,np,nci,nri,nbg,nbgc,1,BcSmat,BcSmatT,Aii,Acc, &
                          Aic,Air,Aci,Ari,Arc,Acr,Amat,Minc,Dcc,Uc,tolc)

!!-----------------------------------------------------------------------------------------------
    !! STEP 62 : Scatter
    CALL MPI_BCAST(Uc,nbgc*1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call multiply(BcSmat,Uc,Ucc,nci*1,nbgc*1,1)
    call multiply(Aic,Ucc,u11,(np-nb)*1,nci*1,1)
    Utop = Fi - u11
    call multiply(Arc,Ucc,u15,nri*1,nci*1,1)
    Ubot = Fr - Pb - u15

    !! STEP 63 & 64 : Solve
    !!!-------------------inv(Srr)*rhsR---------------------!!!
    u22(1:((np-nb)*1))= Utop
    u22(((np-nb)*1+1):(np-nci)*1)= Ubot          !u1
    UiUr = u22
    call dpotrs('L',(np-nci)*1,1,Amat,(np-nci)*1,UiUr,(np-nci)*1,ierr)
    UiS = UiUr(1:((np-nb)*1))
    UrS = UiUr(((np-nb)*1+1):(np-nci)*1)


END SUBROUTINE solve_detfetidp


!!***************************************************************************************
!! Coarse Problem: Lumped-PCGM Solver

SUBROUTINE solve_coarsepcgm(pid,nb,np,nci,nri,nbg,nbgc,npceout,BcSmat,BcSmatT,Aii,Acc, &
                            Aic,Air,Aci,Ari,Arc,Acr,Amat,Minc,Dc,Zc,tolc)

    use mpi

    integer :: maxiter = 100
    integer :: pid,nb,np,nbg,ierr,j,npceout,nci,nri,nbgc
    double precision :: tolc

    double precision :: Aii((np-nb)*npceout,(np-nb)*npceout), Acc(nci*npceout,nci*npceout)
    double precision :: Air((np-nb)*npceout,(nb-nci)*npceout), Aic((np-nb)*npceout,nci*npceout)
    double precision :: Ari((nb-nci)*npceout,(np-nb)*npceout), Aci(nci*npceout,(np-nb)*npceout)
    double precision :: Arc((nb-nci)*npceout,nci*npceout), Acr(nci*npceout,(nb-nci)*npceout)
    double precision :: BcSmat(nci*npceout,nbgc*npceout), BcSmatT(nbgc*npceout,nci*npceout)
    double precision :: Amat((np-nci)*npceout,(np-nci)*npceout)
    double precision :: Dc(nbgc*npceout), Zc(nbgc*npceout)

    double precision :: u11((np-nb)*npceout),u12((np-nb)*npceout),u13(nri*npceout)
    double precision :: u14(nri*npceout),DcR1(nri*npceout),DcR2(nri*npceout),u22((np-nci)*npceout)
    double precision :: u23(nci*npceout),u24(nci*npceout),DcR3(nci*npceout),DcR4(nci*npceout)
    double precision :: Minc(nci*npceout,nci*npceout),Pb_gc(nbgc*npceout),out3c((np-nci)*npceout)
    double precision :: RZbc(nbgc*npceout), DcR(nci*npceout),out13(nci*npceout),Zb_gc(nbgc*npceout)
    double precision :: Qbr(nci*npceout),RQbc(nbgc*npceout),Qb_gc(nbgc*npceout)
    double precision :: rho_nextc,rho_currc, alphac, betac, errc


!!----------------------------------------------------------------------------------------
    !!STEP 2 : Preconditioning
    if (pid .eq. 0) print*, 'PCGM for CourseProblem...'
    !!STEP 3 : Scatter
    call multiply(BcSmat,Dc,DcR,nci*npceout,nbgc*npceout,1)
    !!STEP 4 : Solve
    out13 = DcR
    call dpotrs('L',nci*npceout,1,Minc,nci*npceout,out13,nci*npceout,ierr)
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

        !!STEP 12 : Compute
        !!!-------------------Section1/Parallel MatrixVector Product ---------------------!!!
        !!! Src*v1 = [Arc - (Ari *inv(Aii)*Aic)]*DcR
        call multiply(Aic,DcR,u11,(np-nb)*npceout,nci*npceout,1)
        u12 = u11
        call dpotrs('L',(np-nb)*npceout,1,Aii,(np-nb)*npceout,u12,(np-nb)*npceout,ierr)
        call multiply(Ari,u12,u13,nri*npceout,(np-nb)*npceout,1)
        call multiply(Arc,DcR,u14,nri*npceout,nci*npceout,1)
        DcR1 = u14 - u13

        !!STEP 13 : Solve
        !!!-------------------Section2/Parallel MatrixVector Product---------------------!!!
        !!! inv(Srr)*DcR2
        u22(:) = 0.0d0
        u22(((np-nb)*npceout+1):(np-nci)*npceout)=DcR1
        out3c = u22
        call dpotrs('L',(np-nci)*npceout,1,Amat,(np-nci)*npceout,out3c,(np-nci)*npceout,ierr)
        DcR2 = out3c(((np-nb)*npceout+1):(np-nci)*npceout)

        !!STEP 14 : Compute
        !!!-------------------Section3/Parallel MatrixVector Product ---------------------!!!
        !!! Scr*DcR2 = [Acr - (Aci *inv(Aii)*Air)]*DcR2
        call multiply(Air,DcR2,u11,(np-nb)*npceout,nri*npceout,1)
        u12 = u11
        call dpotrs('L',(np-nb)*npceout,1,Aii,(np-nb)*npceout,u12,(np-nb)*npceout,ierr)
        call multiply(Aci,u12,u23,nci*npceout,(np-nb)*npceout,1)
        call multiply(Acr,DcR2,u24,nci*npceout,nri*npceout,1)
        DcR3 = u24 - u23

        !!STEP 15 : Compute
        !!!-------------------Section4/Parallel MatrixVector Product ---------------------!!!
        !!! Scc*DcR = [Acc - (Aci *inv(Aii)*Aic)]*DcR
        call multiply(Aic,DcR,u11,(np-nb)*npceout,nci*npceout,1)
        u12 = u11
        call dpotrs('L',(np-nb)*npceout,1,Aii,(np-nb)*npceout,u12,(np-nb)*npceout,ierr)
        call multiply(Aci,u12,u23,nci*npceout,(np-nb)*npceout,1)
        call multiply(Acc,DcR,u24,nci*npceout,nci*npceout,1)
        DcR4 = u24 - u23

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
        print*, 'iteration # ',j,'relative error of', errc
        end if
        !!STEP 23 : Exit
        CALL MPI_BCAST(errc,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        if (errc .lt. tolc) exit

        !!STEP 24: Preconditioing
        CALL MPI_BCAST(Dc,nbgc*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        !!STEP 25 : Scatter
        call multiply(BcSmat,Dc,DcR,nci*npceout,nbgc*npceout,1)
        !!STEP 26 : Solve
        out13 = DcR
        call dpotrs('L',nci*npceout,1,Minc,nci*npceout,out13,nci*npceout,ierr)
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

END SUBROUTINE solve_coarsepcgm
!!!----------------------------------------------------------------------------------------------
!!!!!!!!!! Modifications Ends Here !!!!!!!!!!
!!-----------------------------------------------------------------------------------------------

!!***************************************************************************************
!! BiCSTAB: Bi-conjugate Gardient Stabilized Method:
SUBROUTINE solve_bicgstab(pid,nb,np,nbg,npceout,Aii,Aig,Agi,Agg,Fi,Fg,Ui,Ub,Ub_g,maxiter,tol,direct)

   use mpi

   integer :: pid,nb,np,npceout,nbg,maxiter,direct
   double precision :: tol
   double precision :: Aii((np-nb)*npceout,(np-nb)*npceout),Aig((np-nb)*npceout,nb*npceout)
   double precision :: Agi(nb*npceout,(np-nb)*npceout),Agg(nb*npceout,nb*npceout)
   double precision :: Fi((np-nb)*npceout),Fg(nb*npceout),Ui((np-nb)*npceout),Ub(nb*npceout)
   double precision :: Ub_g(nbg*npceout)

   integer :: ierr,i
   double precision :: rho_prev,rho_prev2,omega,rho_curr, alpha, beta, err
   double precision :: out1((np-nb)*npceout,nb*npceout),out2((np-nb)*npceout),RGi(nbg*npceout)
   double precision :: Si(nb*npceout,nb*npceout), Gi(nb*npceout), Rmat(nb*npceout,nbg*npceout)
   double precision :: RSiR(nbg*npceout,nbg*npceout),S(nbg*npceout,nbg*npceout),calG(nbg*npceout)
   double precision :: rb_g(nbg*npceout),rb(nb*npceout),Minv(nb*npceout,nb*npceout),Zb(nb*npceout)
   double precision :: RZb(nbg*npceout),Zb_g(nbg*npceout),Pb_g(nbg*npceout),Pb(nb*npceout)
   double precision :: Qb(nb*npceout),RQb(nbg*npceout),Qb_g(nbg*npceout),out3((np-nb)*npceout)
   double precision :: MAii((np-nb)*npceout,(np-nb)*npceout), temp((np-nb),(np-nb))
   double precision :: Aiiinv((np-nb)*npceout,(np-nb)*npceout),Minvinv(nb*npceout,nb*npceout)
   double precision :: rtilde(nbg*npceout), vb_g(nbg*npceout), Ptilde(nbg*npceout)
   double precision :: sb_g(nbg*npceout), stilde(nbg*npceout), tb_g(nbg*npceout)
   double precision :: incr(nbg*npceout), Mt(nbg*npceout), Ms(nbg*npceout)

   Ub_g(:) = 0.0d0
   Minv = Agg

   if (pid .eq. 0) print*, 'inverting Aii, matrix of dimension ',(np-nb)*npceout
   call invert((np-nb)*npceout,Aii,Aiiinv)

   if (pid .eq. 0) print*, 'inverting M, matrix of dimension ',nb*npceout
   call invert(nb*npceout,Minv,Minvinv)

   if (pid .eq. 0) print*, 'Initializing BICGSTAB...'

   ! Get b, right-hand side
   call multiply(Aiiinv,Fi,out2,(np-nb)*npceout,(np-nb)*npceout,1)
   call multiply(Agi,out2,Gi,nb*npceout,(np-nb)*npceout,1)
   Gi = Fg - Gi
   call getubg(pid,nb,nbg,npceout,RGi,Gi)
   CALL MPI_REDUCE(RGi,rb_g,nbg*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
   if (pid .eq. 0) rtilde = rb_g

   do i = 1,maxiter
      if (pid .eq. 0) then
         rho_prev = dot_product(rtilde,rb_g)
         if (i .eq. 1) then
            Pb_g = rb_g
         else
            beta = (rho_prev/rho_prev2)*(alpha/omega)
            Pb_g = rb_g + beta*(Pb_g-omega*vb_g)
         end if
      end if
      
      !solve M ptilde = p
      CALL MPI_BCAST(Pb_g,nbg*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      call getub(pid,nb,nbg,npceout,Pb_g,rb)
      call multiply(Minvinv,rb,Zb,nb*npceout,nb*npceout,1)
      call getubg(pid,nb,nbg,npceout,RZb,Zb)
      CALL MPI_REDUCE(RZb,Ptilde,nbg*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

      ! v = A ptilde
      CALL MPI_BCAST(Ptilde,nbg*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      call getub(pid,nb,nbg,npceout,Ptilde,Pb)
      call multiply(Aig,Pb,out2,(np-nb)*npceout,nb*npceout,1)
      call multiply(Aiiinv,out2,Ui,(np-nb)*npceout,(np-nb)*npceout,1)
      call multiply(Agi,Ui,out2,nb*npceout,(np-nb)*npceout,1)
      call multiply(Agg,Pb,Qb,nb*npceout,nb*npceout,1)
      Qb = Qb - out2
      call getubg(pid,nb,nbg,npceout,RQb,Qb)
      CALL MPI_REDUCE(RQb,vb_g,nbg*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

      if (pid .eq. 0) then
         alpha = rho_prev/dot_product(rtilde,vb_g)
         sb_g = rb_g - alpha*vb_g
      end if

      !solve M stilde = s
      CALL MPI_BCAST(sb_g,nbg*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      call getub(pid,nb,nbg,npceout,sb_g,rb)
      call multiply(Minvinv,rb,Zb,nb*npceout,nb*npceout,1)
      call getubg(pid,nb,nbg,npceout,RZb,Zb)
      CALL MPI_REDUCE(RZb,stilde,nbg*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

      ! t = A stilde
      CALL MPI_BCAST(stilde,nbg*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      call getub(pid,nb,nbg,npceout,stilde,Pb)
      call multiply(Aig,Pb,out2,(np-nb)*npceout,nb*npceout,1)
      call multiply(Aiiinv,out2,Ui,(np-nb)*npceout,(np-nb)*npceout,1)
      call multiply(Agi,Ui,out2,nb*npceout,(np-nb)*npceout,1)
      call multiply(Agg,Pb,Qb,nb*npceout,nb*npceout,1)
      Qb = Qb - out2
      call getubg(pid,nb,nbg,npceout,RQb,Qb)
      CALL MPI_REDUCE(RQb,tb_g,nbg*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
        
        !!solve M Ms = s
        !CALL MPI_BCAST(sb_g,nbg*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        !call getub(pid,nb,nbg,npceout,sb_g,rb)
        !call multiply(Minvinv,rb,Zb,nb*npceout,nb*npceout,1)
        !call getubg(pid,nb,nbg,npceout,RZb,Zb)
        !CALL MPI_REDUCE(RZb,Ms,nbg*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
        !
        !!solve M Mt = t
        !CALL MPI_BCAST(tb_g,nbg*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        !call getub(pid,nb,nbg,npceout,tb_g,rb)
        !call multiply(Minvinv,rb,Zb,nb*npceout,nb*npceout,1)
        !call getubg(pid,nb,nbg,npceout,RZb,Zb)
        !CALL MPI_REDUCE(RZb,Mt,nbg*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

      if (pid .eq. 0) then
         omega = dot_product(tb_g,sb_g)/dot_product(tb_g,tb_g)
         !!omega = dot_product(Mt,Ms)/dot_product(Mt,Mt)
         incr = alpha*Ptilde + omega*stilde
         err = dot_product(incr,incr)/dot_product(Ub_g,Ub_g)
         Ub_g = Ub_g + incr
         rb_g = sb_g - omega*tb_g
         rho_prev2 = rho_prev
         print*, 'iteration # ', i, ', relative error of ', err, 'and sum of Ub of ', sum(Ub_g)
      end if

      CALL MPI_BCAST(err,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      if (err .lt. tol) exit
   end do

   CALL MPI_BCAST(Ub_g,nbg*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)

   call getub(pid,nb,nbg,npceout,Ub_g,Ub)
   call multiply(Aig,Ub,out2,(np-nb)*npceout,nb*npceout,1)
   call multiply(Aiiinv,Fi-out2,Ui,(np-nb)*npceout,(np-nb)*npceout,1)

END SUBROUTINE solve_bicgstab


!!***************************************************************************************
SUBROUTINE solve_pcgsm(pid,nb,np,nbg,npceout,Aii,Aig,Agi,Agg,Fi,Fg,Ui,Ub,Ub_g,maxiter,tol,direct)

   use mpi

   integer :: pid,nb,np,npceout,nbg,maxiter,direct
   double precision :: tol
   double precision :: Aii((np-nb)*npceout,(np-nb)*npceout),Aig((np-nb)*npceout,nb*npceout)
   double precision :: Agi(nb*npceout,(np-nb)*npceout),Agg(nb*npceout,nb*npceout)
   double precision :: Fi((np-nb)*npceout),Fg(nb*npceout),Ui((np-nb)*npceout),Ub(nb*npceout)
   double precision :: Ub_g(nbg*npceout)

   integer :: ierr,i
   double precision :: rho_prev,rho_prev2,omega,rho_curr, alpha, beta, err
   double precision :: out1((np-nb)*npceout,nb*npceout),out2((np-nb)*npceout),RGi(nbg*npceout)
   double precision :: Si(nb*npceout,nb*npceout), Gi(nb*npceout), Rmat(nb*npceout,nbg*npceout)
   double precision :: RSiR(nbg*npceout,nbg*npceout),S(nbg*npceout,nbg*npceout),calG(nbg*npceout)
   double precision :: rb_g(nbg*npceout),rb(nb*npceout),Minv(nb*npceout,nb*npceout),Zb(nb*npceout)
   double precision :: RZb(nbg*npceout),Zb_g(nbg*npceout),Pb_g(nbg*npceout),Pb(nb*npceout)
   double precision :: Qb(nb*npceout),RQb(nbg*npceout),Qb_g(nbg*npceout),out3((np-nb)*npceout)
   double precision :: MAii((np-nb)*npceout,(np-nb)*npceout), temp((np-nb),(np-nb))
   double precision :: Aiiinv((np-nb)*npceout,(np-nb)*npceout),Minvinv(nb*npceout,nb*npceout)
   double precision :: rtilde(nbg*npceout), vtilde(nbg*npceout), Ptilde(nbg*npceout)
   double precision :: sb_g(nbg*npceout), utilde(nbg*npceout), qtilde(nbg*npceout)
   double precision :: incr(nbg*npceout), usb_g(nbg*npceout), qsb_g(nbg*npceout)

   Ub_g(:) = 0.0d0
   Minv = Agg

   call invert((np-nb)*npceout,Aii,Aiiinv)
   call invert(nb*npceout,Minv,Minvinv)

   if (pid .eq. 0) print*, 'Initializing PCGSM...'

   ! Get b, right-hand side
   call multiply(Aiiinv,Fi,out2,(np-nb)*npceout,(np-nb)*npceout,1)
   call multiply(Agi,out2,Gi,nb*npceout,(np-nb)*npceout,1)
   Gi = Fg - Gi
   call getubg(pid,nb,nbg,npceout,RGi,Gi)
   CALL MPI_REDUCE(RGi,rb_g,nbg*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
   if (pid .eq. 0) rtilde = rb_g

   do i = 1,maxiter
      if (pid .eq. 0) then
         rho_prev = dot_product(rtilde,rb_g)
         if (i .eq. 1) then
            usb_g = rb_g
            Pb_g = usb_g
         else
            beta = rho_prev/rho_prev2
            usb_g = rb_g + beta*qsb_g
            Pb_g = usb_g + beta*(qsb_g+beta*Pb_g)
         end if
      end if
      
      !solve M ptilde = p
      CALL MPI_BCAST(Pb_g,nbg*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      call getub(pid,nb,nbg,npceout,Pb_g,rb)
      call multiply(Minvinv,rb,Zb,nb*npceout,nb*npceout,1)
      call getubg(pid,nb,nbg,npceout,RZb,Zb)
      CALL MPI_REDUCE(RZb,Ptilde,nbg*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

      ! vtilde = A ptilde
      CALL MPI_BCAST(Ptilde,nbg*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      call getub(pid,nb,nbg,npceout,Ptilde,Pb)
      call multiply(Aig,Pb,out2,(np-nb)*npceout,nb*npceout,1)
      call multiply(Aiiinv,out2,Ui,(np-nb)*npceout,(np-nb)*npceout,1)
      call multiply(Agi,Ui,out2,nb*npceout,(np-nb)*npceout,1)
      call multiply(Agg,Pb,Qb,nb*npceout,nb*npceout,1)
      Qb = Qb - out2
      call getubg(pid,nb,nbg,npceout,RQb,Qb)
      CALL MPI_REDUCE(RQb,vtilde,nbg*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

      if (pid .eq. 0) then
         alpha = rho_prev/dot_product(rtilde,vtilde)
         qsb_g = usb_g - alpha*vtilde
      end if

      !solve M utilde = u + q
      if (pid .eq. 0) usb_g = usb_g +qsb_g
      CALL MPI_BCAST(usb_g,nbg*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      call getub(pid,nb,nbg,npceout,usb_g,rb)
      call multiply(Minvinv,rb,Zb,nb*npceout,nb*npceout,1)
      call getubg(pid,nb,nbg,npceout,RZb,Zb)
      CALL MPI_REDUCE(RZb,utilde,nbg*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

      if (pid .eq. 0) then
         incr = alpha*utilde
         err = dot_product(incr,incr)/dot_product(Ub_g,Ub_g)
         Ub_g = Ub_g + incr
         print*, 'iteration # ', i, ', relative error of ', err, 'and sum of Ub of ', sum(Ub_g)
      end if

      CALL MPI_BCAST(err,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      if (err .lt. tol) exit

      ! qtilde = A utilde
      CALL MPI_BCAST(utilde,nbg*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      call getub(pid,nb,nbg,npceout,utilde,Pb)
      call multiply(Aig,Pb,out2,(np-nb)*npceout,nb*npceout,1)
      call multiply(Aiiinv,out2,Ui,(np-nb)*npceout,(np-nb)*npceout,1)
      call multiply(Agi,Ui,out2,nb*npceout,(np-nb)*npceout,1)
      call multiply(Agg,Pb,Qb,nb*npceout,nb*npceout,1)
      Qb = Qb - out2
      call getubg(pid,nb,nbg,npceout,RQb,Qb)
      CALL MPI_REDUCE(RQb,qtilde,nbg*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

      if (pid .eq. 0) then
         rb_g = rb_g - alpha*qtilde
         rho_prev2 = rho_prev
      end if
   end do

   CALL MPI_BCAST(Ub_g,nbg*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)

   call getub(pid,nb,nbg,npceout,Ub_g,Ub)
   call multiply(Aig,Ub,out2,(np-nb)*npceout,nb*npceout,1)
   call multiply(Aiiinv,Fi-out2,Ui,(np-nb)*npceout,(np-nb)*npceout,1)

END SUBROUTINE solve_pcgsm


!!***************************************************************************************
!!***************************************************************************************
!!! OLD SOLVERS : BY MK
SUBROUTINE solve_pcgm(pid,nb,np,nbg,npceout,Aii,Aig,Agi,Agg,Fi,Fg,Ui,Ub,Ub_g,maxiter,tol,direct)

    use mpi

    integer :: pid,nb,np,npceout,nbg,maxiter,direct
    double precision :: tol
    double precision :: Aii((np-nb)*npceout,(np-nb)*npceout),Aig((np-nb)*npceout,nb*npceout)
    double precision :: Agi(nb*npceout,(np-nb)*npceout),Agg(nb*npceout,nb*npceout)
    double precision :: Fi((np-nb)*npceout),Fg(nb*npceout),Ui((np-nb)*npceout),Ub(nb*npceout)
    double precision :: Ub_g(nbg*npceout)

    integer :: ierr,i
    double precision :: rho_next,rho_curr, alpha, beta, err
    double precision :: out1((np-nb)*npceout,nb*npceout),out2((np-nb)*npceout),RGi(nbg*npceout)
    double precision :: Si(nb*npceout,nb*npceout), Gi(nb*npceout), Rmat(nb*npceout,nbg*npceout)
    double precision :: RSiR(nbg*npceout,nbg*npceout),S(nbg*npceout,nbg*npceout),calG(nbg*npceout)
    double precision :: rb_g(nbg*npceout),rb(nb*npceout),Minv(nb*npceout,nb*npceout),Zb(nb*npceout)
    double precision :: RZb(nbg*npceout),Zb_g(nbg*npceout),Pb_g(nbg*npceout),Pb(nb*npceout)
    double precision :: Qb(nb*npceout),RQb(nbg*npceout),Qb_g(nbg*npceout),out3((np-nb)*npceout)
    double precision :: MAii((np-nb)*npceout,(np-nb)*npceout), temp((np-nb),(np-nb))

    double precision :: t1
    double precision :: t2
    integer :: c12,c22,cr2


    Ub_g(:) = 0.0d0
    Minv = Agg


    if (direct .eq. 1) then
    if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Aii (',(np-nb)*npceout,')'
    call dpotrf('L',(np-nb)*npceout,Aii,(np-nb)*npceout,ierr)
    if (ierr .ne. 0) print*, 'Error in factorizing Aii! Processor # ', pid
    else
    MAii(:,:) = 0.0d0
    call invert((np-nb),Aii(1:(np-nb),1:(np-nb)),temp)
    do i = 1,npceout
    MAii((i-1)*(np-nb)+1:i*(np-nb),(i-1)*(np-nb)+1:i*(np-nb)) = temp
    end do
    end if

    call system_clock(count_rate=cr2)
    call cpu_time(t1)
    call system_clock(c12)

    if (pid .eq. 0) print*, 'Obtaining Cholesky Decomposition of Minv(',nb*npceout,')'
    call dpotrf('L',nb*npceout,Minv,nb*npceout,ierr)
    if (ierr .ne. 0) print*, 'Error in factorizing Minv! Processor # ', pid

    if (pid .eq. 1) then
    call cpu_time(t2)
    call system_clock(c22)
    print*, 'Cholesky-Time', dble(c22-c12)/dble(cr2), 'seconds (', t2-t1, 'cpu time)'
    end if

    if (pid .eq. 0) print*, 'Initializing PCGM...'
    if (direct .eq. 1) then
    out2 = Fi
    call dpotrs('L',(np-nb)*npceout,1,Aii,(np-nb)*npceout,out2,(np-nb)*npceout,ierr)
    else
    call pcgm(pid,(np-nb)*npceout,Aii,out2,Fi,10000,1.0d-10,1,MAii)
    end if
    call multiply(Agi,out2,Gi,nb*npceout,(np-nb)*npceout,1)
    Gi = Fg - Gi
    call getubg(pid,nb,nbg,npceout,RGi,Gi)
    CALL MPI_REDUCE(RGi,rb_g,nbg*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
    CALL MPI_BCAST(rb_g,nbg*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call getub(pid,nb,nbg,npceout,rb_g,rb)
    Zb = rb
    call dpotrs('L',nb*npceout,1,Minv,nb*npceout,Zb,nb*npceout,ierr)
    call getubg(pid,nb,nbg,npceout,RZb,Zb)
    CALL MPI_REDUCE(RZb,Zb_g,nbg*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

    if (pid .eq. 0) Pb_g = Zb_g
    if (pid .eq. 0) rho_next = dot_product(rb_g,Zb_g)

    out2(:) = 0.0d0
    do i = 1,maxiter
        CALL MPI_BCAST(Pb_g,nbg*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        call getub(pid,nb,nbg,npceout,Pb_g,Pb)
        call multiply(Aig,Pb,out2,(np-nb)*npceout,nb*npceout,1)
        if (direct .eq. 1) then
        Ui = out2
        call dpotrs('L',(np-nb)*npceout,1,Aii,(np-nb)*npceout,Ui,(np-nb)*npceout,ierr)
        else
        call pcgm(pid,(np-nb)*npceout,Aii,Ui,out2,10000,1.0d-10,1,MAii)
        end if

        call multiply(Agi,Ui,out2,nb*npceout,(np-nb)*npceout,1)

        call multiply(Agg,Pb,Qb,nb*npceout,nb*npceout,1)
        Qb = Qb - out2

        call getubg(pid,nb,nbg,npceout,RQb,Qb)
        CALL MPI_REDUCE(RQb,Qb_g,nbg*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
        if (pid .eq. 0) then
        rho_curr = rho_next
        alpha = rho_curr/dot_product(Qb_g,Pb_g)
        err = alpha*alpha*dot_product(Pb_g,Pb_g)/dot_product(Ub_g,Ub_g)
        Ub_g = Ub_g + alpha*Pb_g
        rb_g = rb_g - alpha*Qb_g
        print*, 'iteration # ', i, ', relative error of ', err, 'and sum of Ub of ', sum(Ub_g)
        end if
        CALL MPI_BCAST(err,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        if (err .lt. tol) exit
        CALL MPI_BCAST(rb_g,nbg*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
        call getub(pid,nb,nbg,npceout,rb_g,rb)
        Zb = rb
        call dpotrs('L',nb*npceout,1,Minv,nb*npceout,Zb,nb*npceout,ierr)
        call getubg(pid,nb,nbg,npceout,RZb,Zb)
        CALL MPI_REDUCE(RZb,Zb_g,nbg*npceout,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
        if (pid .eq. 0) then
        rho_next = dot_product(rb_g,Zb_g)
        beta = rho_next/rho_curr
        Pb_g = Zb_g + beta*Pb_g
        end if
    end do

    CALL MPI_BCAST(Ub_g,nbg*npceout,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)

    call getub(pid,nb,nbg,npceout,Ub_g,Ub)
    call multiply(Aig,Ub,out2,(np-nb)*npceout,nb*npceout,1)
    if (direct .eq. 1) then
    Ui = Fi-out2
    call dpotrs('L',(np-nb)*npceout,1,Aii,(np-nb)*npceout,Ui,(np-nb)*npceout,ierr)
    else
    call pcgm(pid,(np-nb)*npceout,Aii,Ui,Fi-out2,10000,1.0d-10,1,MAii)
    end if

END SUBROUTINE solve_pcgm


END MODULE solvers

!!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%