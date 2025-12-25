!! Main Code: By Ajit Desai, 02/2016, Mohammad Khalil, 1/2012
!! purpose: is to define inputs, to construct PETSc-DetFEM and PETSc-KSP-solvers
!
!input:
!  MESH-Data:
!      pg eg tg     : points: elements: triangles: for global or whole domain
!      npg neg ntg  : number of points, elements & triangles for global or whole domain
!      np ne nt     : number of points, elements & triangles for local or whole domain
!      nb nbg       : number of boundary nodes, local & global
!      nci nri      : number of corner and remaining nodes, local
!      nbgc nbgr    : number of corner and remaining nodes, global
!  MPI-Data:
!      pid          : Processor ID
!      nproc        : number of processors
!      ierr         : MPI/PETSc errors
!  output:
!      Ui Ub        : solution vectors, local
!      Ub_g         : solution vector, global
!      dbounds      : physical domain limits : x=[0,1], y=[0,1] : for unit square
!!
!!---------------------------------------------------------------------------------------

PROGRAM main


! Included at main.F90:30:
! 
!        INTEGER MPI_SOURCE, MPI_TAG, MPI_ERROR
!                          1
! main.F90:27.7:
! 
!    use PETScSolvers
!        2
! Error: Symbol 'mpi_source' at (1) conflicts with symbol from module 'mpi_constants', use-associated at (2)
! mpif.h:10:30: Error: Cannot change attributes of USE-associated symbol mpi_source at (1)




   use common
   use myCommon
   use PETScSolvers, ONLY:PETSc_detnncpcgm
   
   implicit none

include 'mpif.h'

!!---------------------------------------------------------------------------------------
!! MPI-Data
   integer :: ierr, pid

!! Exit-Criteria
    integer, parameter                            :: maxiter = 1000
    double precision, parameter                   :: tol = 1.0d-9

!! Mesh-Data
    character(len=255)                            :: label, extension
    integer                                       :: npg, neg, ntg, nbg
    integer                                       :: np, ne, nt, nb
    integer                                       :: nci, nri, nbgc, nbgr
    integer, allocatable, dimension(:,:)          :: eg, e
    integer, allocatable, dimension(:,:)          :: tg, t
    double precision, allocatable, dimension(:,:) :: pg, p

!! FEM & DDM-Data
    double precision, allocatable, dimension(:)   :: Ub_g, U_g, U_gi
    double precision, allocatable, dimension(:)   :: Ui, Ub

!! Other-Data
    double precision                              :: amp, const_diff
    double precision                              :: time1, time2
    double precision, dimension(2,2)              :: dbounds
    integer                                       :: c1,c2,cr  


!!---------------------------------------------------------------------------------------
!! MPI initiation
    CALL MPI_INIT(ierr)
    CALL MPI_COMM_RANK(MPI_COMM_WORLD,pid,ierr)

!!---------------------------------------------------------------------------------------
!!!!!!!!!!! Pre-Processing: Memory-Allocation / Assembly / Distribution of Amat
!!---------------------------------------------------------------------------------------
!!*** Pre-Processing Time T1 ***!!
    call system_clock(count_rate=cr)
    call system_clock(c1)
    call cpu_time(time1)

!! Other required data : global
    if (pid .eq. 0) then
        call readdbounds(dbounds)
    end if
    CALL MPI_BCAST(dbounds,4,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    amp = 3.416d0
    const_diff = 1                       !!3.0d-2! 1e-1 for coarse mesh

!!! Read mesh data : Global
    if (pid .eq. 0) then
        extension = ''
        call readmeshdim(npg,neg,ntg,nbg,extension)
        call readgcrdim(nbgc,nbgr)
        allocate(pg(2,npg),eg(3,neg),tg(3,ntg))
        call readmeshdata(pg,eg,tg,npg,neg,ntg,extension)
    end if
    CALL MPI_BCAST(npg,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    CALL MPI_BCAST(nbg,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    CALL MPI_BCAST(nbgr,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    CALL MPI_BCAST(nbgc,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)

!! Read mesh data : local
    call int2str(extension,pid+1,4)
    extension = trim(extension)
    call readmeshdim(np,ne,nt,nb,extension)
    call readcrdim(nci,nri,extension)

!!!-----------------------------------------------------------------------------------------
!! Dynamic memory allocation
    allocate(p(2,np),e(3,ne),t(3,nt))
    allocate(Ui((np-nb)),Ub(nb),Ub_g(nbg),U_gi(npg),U_g(npg))

!!Read mesh data : local
    call readmeshdata(p,e,t,np,ne,nt,extension)

!!*** Pre-Processing Time T2 ***!!
    if (pid .eq. 0) then
        call cpu_time(time2)
        call system_clock(c2)
        print*, 'Time taken for pre-processing', dble(c2-c1)/dble(cr),'seconds'
        !print*, 'CPU-Time for pre-processing', time2-time1,'seconds'
    end if

!!!-----------------------------------------------------------------------------------------
!!*** Processing Time T1 ***!!!
    call cpu_time(time1)
    call system_clock(c1)

!!------------------------------------------------------------------------------------------
!!!!!!!!! Main Process: Calling Solvers : Sparse-PETSc-Iterative Solver For interior
!!------------------------------------------------------------------------------------------
!!!Sparse-PETSc-Iterative-Solver

!! One-Level PCGM : PETSc Iterative : All PETSc Assembled
    !call PETSc_detlpcgm(pid,p,e,t,np,ne,nt,nb,nbg,amp,dbounds,const_diff,&
    !                    Ui,Ub,Ub_g,maxiter,tol)

!! Two-Level PCGM : PETSc iterative : All PETSc Assembled
    call PETSc_detnncpcgm(pid,p,e,t,np,ne,nt,nb,nbg,nri,nci,nbgc,amp,dbounds,&
                          const_diff,Ui,Ub,Ub_g,maxiter,tol)

!! Dense Direct Solve : Fortran Assembled
    !call PETSCc_direct(pid,Aii,Aig,Agi,Agg,Fi,Fg, np, nb,nbg, ne, nt,&
    !                   amp, dbounds, const_diff, Ui,Ub,Ub_g)
!! PETSc iterative Solve : PETSc Assembled : Only Aii, Agg
    !call PETSc_detlpcgmStd(pid,p,e,t,np,ne,nt,nb,nbg,&
    !                       amp,dbounds,const_diff,Aig,Agi,Fi,Fg,Ui,Ub,Ub_g)
!!!------------------------------------------------------------------------------------------
!!*** Processing Time T2 ***!!!
    if (pid .eq. 0) then
        call cpu_time(time2)
        call system_clock(c2)
        print*, 'Time taken by solver', dble(c2-c1)/dble(cr),'seconds'
        print*, 'CPU-Time taken by olver',time2-time1,'seconds'
    end if


!!------------------------------------------------------------------------------------------
!!!!!!!!!!! Post-Processing: Creating Final Solution/Writing Output Files
!!------------------------------------------------------------------------------------------
    call construct_coln(pid,Ui,U_gi)
    CALL MPI_REDUCE(U_gi,U_g,npg,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
    if (pid .eq. 0) then
        call construct_coln_boundary(Ub_g,U_g)
        label='out_deterministic.vtk'
        call writevtk(label,pg,tg,U_g,npg,ntg)
    end if

!!------------------------------------------------------------------------------------------
!! Dynamic memory de-allocation
    if (pid .eq. 0) then
        deallocate(pg,eg,tg)
    end if
    deallocate(p,e,t,Ui,Ub,Ub_g,U_g,U_gi)


CALL MPI_FINALIZE(ierr)

END PROGRAM main
!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%END%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%END%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!
!!!!!! EXTRA USEFUL DATA !!!!!
!!allocate(Asii((np-nb),(np-nb)),Asgg(nb,nb),Asig((np-nb),nb),Asgi(nb,(np-nb)),&
!!Asic((np-nb),nci),Asci(nci,(np-nb)),Asir((np-nb),(nb-nci)),Asri((nb-nci),(np-nb)),&
!!Asrc((nb-nci),nci),Ascr(nci,(nb-nci)),Ascc(nci,nci),Asrr((nb-nci),(nb-nci)))
!!allocate(Fsi(np-nb),Fsg(nb),Fsr(nri),Fsc(nci))
!!!-----------------------------------------------------------------------------------------------
!!! To assemble matrix & vector
!!! initializing all blocks-matrix by assinging zeros
!    Asii(:,:) = 0.0d0
!    Asig(:,:) = 0.0d0
!    Asgi(:,:) = 0.0d0
!    Asgg(:,:) = 0.0d0
!    Ascc(:,:) = 0.0d0
!    Asrr(:,:) = 0.0d0
!    Asrc(:,:) = 0.0d0
!    Ascr(:,:) = 0.0d0
!    Asic(:,:) = 0.0d0
!    Asir(:,:) = 0.0d0
!    Asri(:,:) = 0.0d0
!    Asci(:,:) = 0.0d0
!!! Assemble subdomian level block-matrices
!!! Advection Term
!call assemblematrix(Asii,Asgg,Asig,Asgi,Asic,Asci,Asir,Asri,Asrc,Ascr,Ascc,Asrr,&
!                    p,e,t,np,ne,nt,nb,nci,1,0.0d0,[0.0d0,0.0d0,0.0d0,0.0d0],&
!                    [0.0d0,0.0d0,0.0d0,0.0d0],0.0d0,[0.0d0,0.0d0,0.0d0],dbounds,0,0)
!!! Diffusion Term
!call assemblematrix(Asii,Asgg,Asig,Asgi,Asic,Asci,Asir,Asri,Asrc,Ascr,Ascc,Asrr,&
!                    p,e,t,np,ne,nt,nb,nci,2,const_diff,[0.0d0,0.0d0,0.0d0,0.0d0],&
!                    [0.0d0,0.0d0,0.0d0,0.0d0],0.0d0,[0.0d0,0.0d0,0.0d0],dbounds,1,1)
!
!
!
!Fsi(:) = 0.0d0
!Fsg(:) = 0.0d0
!Fsr(:) = 0.0d0
!Fsc(:) = 0.0d0
!call assemblevector(Fsi,Fsg,Fsr,Fsc, p, e, t, np, ne, nt, nb, nci, amp, dbounds)
!!!------------------------------------------------------------------------------------------
!! Original Dense-Lumped-PCGM-Solver
!
!call cpu_time(time1)
!call system_clock(c1)
!    !call solve_detlpcgm(pid,nb,np,nbg,Aii,Aig,Agi,Agg,Fi,Fg,Ui,Ub,Ub_g,1000,1.0d-10)
!    !call solve_direct(pid,nb,np,nbg,1,Aii,Aig,Agi,Agg,Fi,Fg,Ui,Ub,Ub_g)
!call solve_detnncpcgm(pid,nb,np,nbg,nri,nci,nbgc,Aii,Aig,Agi,Agg,Air,Aic,Ari,Aci,&
!                      Arr,Acc,Arc,Acr,Fi,Fg,Ui,Ub,Ub_g,1.0d-10)
!    call construct_coln(pid,Ui,U_gi)
!    CALL MPI_REDUCE(U_gi,U_g,npg,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
!    if (pid .eq. 0) then
!        call construct_coln_boundary(Ub_g,U_g)
!        label='out_deterministic.vtk'
!        call writevtk(label,pg,tg,U_g,npg,ntg)
!    end if
!
!if (pid .eq. 0) then
!    call cpu_time(time2)
!    call system_clock(c2)
!    print*, 'CPU Time taken with LAPACK-PCGM solver is',time2-time1,'seconds'
!end if
!call solve_detlpcgm(pid,nb,np,nbg,Aii,Aig,Agi,Agg,Fi,Fg,Ui,Ub,Ub_g,1000,1.0d-6)
!call solve_detnncpcgm(pid,nb,np,nbg,nri,nci,nbgc,Aii,Aig,Agi,Agg,Air,Aic,Ari,Aci,&
!                       Arr,Acc,Arc,Acr,Fi,Fg,Ui,Ub,Ub_g,1.0d-10)
!!deallocate(Asii,Asgg,Asig,Asgi,Asic,Asci,Asir,Asri,Asrc,Ascr,Ascc,Asrr)
!deallocate(Fsi,Fsg,Fsr,Fsc)
!
