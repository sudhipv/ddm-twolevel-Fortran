!! This MODULE is a part of HPSFEM package : Ajit Desai : Dec 2015
!! This is the common MODULE contains various subrountines for PETSc
!! This is mainly written to make use of PETSc for solving FEM or DDM problems
!! If you want to include any other PETSc subroutines, then this is the place
!! Contains: 
!! 1. PETScSolver  : Call PETSc assembled Mat, Vec and solver Ax=b using ksp
!! 2. PETScKSP     : Construct PETSc Ksp
!! 3. GetPetVec    : Directly assemble Sparse-PETSc Vector : No dense vector
!! 4. GetPetMat    : Directly assemble Sparse-PETSc Matrix : No dense Matrix
!! 5. GetPetVecSelf:
!! 6. GetPetMatSelf:
!! 5. GetVec       : Construct PETSc Vector : General Way : Serial/Parallel
!! 6. GetMat       : Construct PETSc Matrix : General Way : Serial/Parallel
!! 7. GetVecSeq    : Construct PETSc Vector : Sequential  : Serial
!! 8. GetMatSeq    : Construct PETSc Matrix : Sequential  : Serial
!! 9. GetVecMPI    : Construct PETSc Vector : MPI format  : Parallel
!!-----------------------------------------------------------------------------------

MODULE PETScommon

use PETScAssembly

!...Including the USE statement here because of error : Derived type ‘tksp/tmat/tpc’ at (1) is being used before it is defined
!PETScommon.F90:49:13:

use petscksp
use petscpc



IMPLICIT NONE


CONTAINS


!!!*********************************************************
!!! Subroutine: To Call PETSc KSP solver in most general way

!!!!SUBROUTINE PETScKSP(ksp,pc,PetMat,PetVec,Solvec,ierr
!!!!              1
!!!!Error: Cannot change attributes of USE-associated symbol petscksp at (1)

!!! Name being changed to PETSc_KSP


SUBROUTINE PETSc_KSP(ksp,pc,PetMat,PetVec,Solvec,ierr)

#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>
#include <petsc/finclude/petscmat.h>
#include <petsc/finclude/petscksp.h>
#include <petsc/finclude/petscpc.h>

    Vec              PetVec,SolVec
    Mat              PetMat
    KSP              ksp
    PC               pc

    PetscErrorCode   ierr

    call KSPCreate(PETSC_COMM_SELF,ksp,ierr)
    call KSPSetFromOptions(ksp,ierr)
    call KSPSetOperators(ksp,PetMat,PetMat,ierr)

    call KSPSetType(ksp,KSPCG,ierr)
    call KSPGetPC(ksp,pc,ierr)
    call PCSetType(pc,PCBJACOBI,ierr)
    !call PCSetType(pc,PCKSP,ierr)

    call KSPSolve(ksp,PetVec,SolVec,ierr)

END SUBROUTINE PETSc_KSP

!!!*********************************************************
!!! Subroutine: To Call PETSc KSP solver in most general way
SUBROUTINE SetPETScKSP(ksp,pc,PetMat,ierr)

#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>
#include <petsc/finclude/petscmat.h>
#include <petsc/finclude/petscksp.h>
#include <petsc/finclude/petscpc.h>

    Mat              PetMat
    KSP              ksp
    PC               pc

    PetscErrorCode   ierr

    call KSPCreate(PETSC_COMM_SELF,ksp,ierr)
    call KSPSetFromOptions(ksp,ierr)
    call KSPSetOperators(ksp,PetMat,PetMat,ierr)

    call KSPSetType(ksp,KSPCG,ierr)
    call KSPGetPC(ksp,pc,ierr)
    call PCSetType(pc,PCBJACOBI,ierr)
    !call PCSetType(pc,PCKSP,ierr)

    !!call KSPSolve(ksp,PetVec,SolVec,ierr)

END SUBROUTINE SetPETScKSP


!!!*********************************************************
!!! Subroutine: To construc PETSc Vector in Sequential Form
SUBROUTINE GetVecSeq(n,fvec,PetVec,Solvec,temp1,ierr)

#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>

    Vec              PetVec,SolVec
    PetscInt         i,ii
    PetscInt         n,one
    PetscScalar      ivec
    PetscErrorCode   ierr

    double precision, dimension(n) :: fvec
    integer, dimension(n)          :: temp1

    call VecCreateSeq(PETSC_COMM_SELF, n, PetVec, ierr)

    call VecDuplicate(PetVec,SolVec,ierr)

    one = 1
    do i = 1,n
        ii = i-1
        temp1(i) = i-1
        ivec = fvec(i)
        call VecSetValues(PetVec,one,ii,ivec,INSERT_VALUES,ierr)
    end do

    call VecAssemblyBegin(PetVec,ierr)
    call VecAssemblyEnd(PetVec,ierr)


END SUBROUTINE GetVecSeq


!!!*********************************************************
!!! Subroutine: To construc PETSc Vector in Sequential Form
SUBROUTINE SetVecSeq(n,fvec,PetVec,ierr)

#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>

    Vec              PetVec
    PetscInt         i,ii
    PetscInt         n,one
    PetscScalar      ivec
    PetscErrorCode   ierr

    double precision, dimension(n) :: fvec
    !integer, dimension(n)          :: temp1
    !call VecCreateSeq(PETSC_COMM_SELF, n, PetVec, ierr)
    !call VecDuplicate(PetVec,SolVec,ierr)

    one = 1
    do i = 1,n
        ii = i-1
        !temp1(i) = i-1
        ivec = fvec(i)
        call VecSetValues(PetVec,one,ii,ivec,INSERT_VALUES,ierr)
    end do

    call VecAssemblyBegin(PetVec,ierr)
    call VecAssemblyEnd(PetVec,ierr)

END SUBROUTINE SetVecSeq


!!!*********************************************************
!!! Subroutine: To construc PETSc Vector in Sequential Form
SUBROUTINE GetVecSeqTemp1(n,PetVec,ierr)

#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>

    Vec              PetVec
    PetscInt         n
    PetscErrorCode   ierr

    call VecCreateSeq(PETSC_COMM_SELF, n, PetVec, ierr)


END SUBROUTINE GetVecSeqTemp1


!!!*********************************************************
!!! Subroutine: To construc PETSc Vector in Sequential Form
SUBROUTINE GetVecSeqTemp2(n,PetVec,Solvec,temp1,ierr)

#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>

    Vec              PetVec,SolVec
    PetscInt         i, n
    PetscErrorCode   ierr

    integer, dimension(n) :: temp1

    call VecCreateSeq(PETSC_COMM_SELF, n, PetVec, ierr)
    call VecDuplicate(PetVec,SolVec,ierr)

    do i = 1,n
        temp1(i) = i-1
    end do

END SUBROUTINE GetVecSeqTemp2


!!!*********************************************************
!!! Subroutine: To call PETSc Assembly Vector in most general way
SUBROUTINE GetPetVec(n,PetVec,SolVec,pg,eg,tg,npg,neg,ntg,amp,dbounds,ierr)

#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>

    Vec              PetVec,SolVec
    PetscInt         i,ii
    PetscInt         n,one
    PetscScalar      ivec
    PetscErrorCode   ierr

    integer :: npg, neg, ntg
    double precision :: amp
    integer, dimension(3,neg) :: eg
    integer, dimension(3,ntg) :: tg
    double precision, dimension(2,npg) :: pg
    double precision, dimension(2,2) :: dbounds

    call VecCreate(PETSC_COMM_WORLD,PetVec,ierr)
    call VecSetFromOptions(PetVec,ierr)
    call VecSetSizes(PetVec,PETSC_DECIDE,n,ierr)
    call VecDuplicate(PetVec,SolVec,ierr)

    call PETScAssemblevector(PetVec, SolVec, pg, eg, tg, npg, neg, ntg, amp, dbounds)

    call VecAssemblyBegin(PetVec,ierr)
    call VecAssemblyEnd(PetVec,ierr)

END SUBROUTINE GetPetVec



!!!*********************************************************
!!! Subroutine: To construc PETSc Matrix in most general way
SUBROUTINE GetPetMat(n,PetMat, pg, eg, tg, npg, neg, ntg, amp, dbounds, meanc, ierr)

#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>
#include <petsc/finclude/petscmat.h>


    Mat              PetMat
    PetscInt         i,j,ii,jj
    PetscInt         n,one
    PetscScalar      imat
    PetscErrorCode   ierr

    integer :: npg, neg, ntg
    double precision :: amp, meanc
    integer, dimension(3,neg) :: eg
    integer, dimension(3,ntg) :: tg
    double precision, dimension(2,npg) :: pg
    double precision, dimension(2,2) :: dbounds

    call MatCreate(PETSC_COMM_WORLD,PetMat,ierr)
    call MatSetFromOptions(PetMat,ierr)
    call MatSetSizes(PetMat,PETSC_DECIDE,PETSC_DECIDE,n,n,ierr)
    call MatSetUp(PetMat,ierr)

    call PETScAssembleADVmatrix(PetMat,pg,eg,tg,npg,neg,ntg,1,0.0d0,[0.0d0,0.0d0,0.0d0,0.0d0],&
                               [0.0d0,0.0d0,0.0d0,0.0d0],0.0d0,[0.0d0,0.0d0,0.0d0],dbounds,0,0)
    call PETScAssembleDIFmatrix(PetMat,pg,eg,tg,npg,neg,ntg,2,meanc,[0.0d0,0.0d0,0.0d0,0.0d0],&
                               [0.0d0,0.0d0,0.0d0,0.0d0], 0.0d0,[0.0d0,0.0d0,0.0d0],dbounds,1,1)

    call MatAssemblyBegin(PetMat,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyEnd(PetMat,MAT_FINAL_ASSEMBLY,ierr)

END SUBROUTINE GetPetMat


!!!*********************************************************
!!! Subroutine: To call PETSc Assembly Vector in most general way
SUBROUTINE GetPetVecSelf(n,PetVec,SolVec,pg,eg,tg,npg,neg,ntg,amp,dbounds,ierr)

#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>

    Vec              PetVec,SolVec
    PetscInt         i,ii
    PetscInt         n,one
    PetscScalar      ivec
    PetscErrorCode   ierr

    integer :: npg, neg, ntg
    double precision :: amp
    integer, dimension(3,neg) :: eg
    integer, dimension(3,ntg) :: tg
    double precision, dimension(2,npg) :: pg
    double precision, dimension(2,2) :: dbounds

    call VecCreateSeq(PETSC_COMM_SELF, n, PetVec, ierr)
    call VecDuplicate(PetVec,SolVec,ierr)

    call PETScAssemblevector(PetVec, SolVec, pg, eg, tg, npg, neg, ntg, amp, dbounds)

    call VecAssemblyBegin(PetVec,ierr)
    call VecAssemblyEnd(PetVec,ierr)

END SUBROUTINE GetPetVecSelf

!!!*********************************************************
!!! Subroutine: To construc PETSc Matrix in most general way
SUBROUTINE GetPetMatSelf(n,PetMat, pg, eg, tg, npg, neg, ntg, amp, dbounds, meanc, ierr)

#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>
#include <petsc/finclude/petscmat.h>

    Mat              PetMat
    PetscInt         i,j,ii,jj
    PetscInt         n,one
    PetscScalar      imat
    PetscErrorCode   ierr

    integer :: npg, neg, ntg
    double precision :: amp, meanc
    integer, dimension(3,neg) :: eg
    integer, dimension(3,ntg) :: tg
    double precision, dimension(2,npg) :: pg
    double precision, dimension(2,2) :: dbounds

    call MatCreateSeqAIJ(PETSC_COMM_SELF, n, n, n,PETSC_NULL_INTEGER, PetMat, ierr)

    call PETScAssembleADVmatrix(PetMat,pg,eg,tg,npg,neg,ntg,1,0.0d0,[0.0d0,0.0d0,0.0d0,0.0d0],&
    [0.0d0,0.0d0,0.0d0,0.0d0],0.0d0,[0.0d0,0.0d0,0.0d0],dbounds,0,0)
    call PETScAssembleDIFmatrix(PetMat,pg,eg,tg,npg,neg,ntg,2,meanc,[0.0d0,0.0d0,0.0d0,0.0d0],&
    [0.0d0,0.0d0,0.0d0,0.0d0], 0.0d0,[0.0d0,0.0d0,0.0d0],dbounds,1,1)

    call MatAssemblyBegin(PetMat,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyEnd(PetMat,MAT_FINAL_ASSEMBLY,ierr)

END SUBROUTINE GetPetMatSelf


!!!*********************************************************
!!! Subroutine: To construc PETSc Vector in most general way
SUBROUTINE GetVec(n,fvec,PetVec,Solvec,ierr)

#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>

    Vec              PetVec,SolVec
    PetscInt         i,ii
    PetscInt         n,one
    PetscScalar      ivec
    PetscErrorCode   ierr

    double precision, dimension(n) :: fvec

    call VecCreate(PETSC_COMM_WORLD,PetVec,ierr)
    call VecSetFromOptions(PetVec,ierr)
    call VecSetSizes(PetVec,PETSC_DECIDE,n,ierr)
    call VecDuplicate(PetVec,SolVec,ierr)

    one = 1
    do i = 1,n
    ii = i-1
    ivec = fvec(i)
    call VecSetValues(PetVec,one,ii,ivec,INSERT_VALUES,ierr)
    end do

    call VecAssemblyBegin(PetVec,ierr)
    call VecAssemblyEnd(PetVec,ierr)

END SUBROUTINE GetVec


!!!*********************************************************
!!! Subroutine: To construc PETSc Matrix in most general way
SUBROUTINE GetMat(n,AMAT,PetMat,ierr)

#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>
#include <petsc/finclude/petscmat.h>


    Mat              PetMat
    PetscInt         i,j,ii,jj
    PetscInt         n,one
    PetscScalar      imat
    PetscErrorCode   ierr

    double precision, dimension(n,n) :: Amat

    call MatCreate(PETSC_COMM_WORLD,PetMat,ierr)
    call MatSetFromOptions(PetMat,ierr)
    call MatSetSizes(PetMat,PETSC_DECIDE,PETSC_DECIDE,n,n,ierr)
    call MatSetUp(PetMat,ierr)

    one = 1
    do i = 1,n
    do j = 1,n
    if (Amat(i,j) .ne. 0) then
    ii = i-1
    jj = j-1
    imat = Amat(i,j)
    call MatSetValues(PetMat,one,ii,one,jj,imat,INSERT_VALUES,ierr)
    end if
    end do
    end do

    call MatAssemblyBegin(PetMat,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyEnd(PetMat,MAT_FINAL_ASSEMBLY,ierr)

END SUBROUTINE GetMat


!!!*********************************************************
!!! Subroutine: To construc PETSc Matrix in Sequential Form
SUBROUTINE GetMatSeq(n,m,Amat,PetMat,ierr)

#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>
#include <petsc/finclude/petscmat.h>


    Mat              PetMat
    PetscInt         i,j,ii,jj
    PetscInt         n,m,nz,one
    PetscScalar      imat
    PetscErrorCode   ierr

    double precision, dimension(n,m) :: Amat

    nz = 12  !! number of non-zeros per row for matrix pre-allocation
    call MatCreateSeqAIJ(PETSC_COMM_SELF,n,m,nz,PETSC_NULL_INTEGER,PetMat,ierr)

    one = 1
    do i = 1,n
    do j = 1,m
        if (Amat(i,j) .ne. 0) then
            ii = i-1
            jj = j-1
            imat = Amat(i,j)
            call MatSetValues(PetMat,one,ii,one,jj,imat,INSERT_VALUES,ierr)
        end if
    end do
    end do

    call MatAssemblyBegin(PetMat,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyEnd(PetMat,MAT_FINAL_ASSEMBLY,ierr)


END SUBROUTINE GetMatSeq

!!!*********************************************************
SUBROUTINE GetVecSeqOneLevel(PFi,PFg,SolVeci,SolVecb,tempi,tempb,p,e,t,np,ne,nt,nb,amp,dbounds,ierr)

#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>

    Vec              PFi,PFg,SolVeci,SolVecb
    PetscInt         i,ii
    PetscInt         ni,one
    PetscScalar      ivec
    PetscErrorCode   ierr

    integer :: np, ne, nt, nb
    double precision :: amp
    integer, dimension(3,ne) :: e
    integer, dimension(3,nt) :: t
    double precision, dimension(2,np) :: p
    double precision, dimension(2,2) :: dbounds

    integer, dimension(np-nb) :: tempi
    integer, dimension(nb) :: tempb

    ni = np-nb
    call VecCreateSeq(PETSC_COMM_SELF, ni, PFi, ierr)
    call VecCreateSeq(PETSC_COMM_SELF, nb, PFg, ierr)

    call VecDuplicate(PFi,SolVeci,ierr)
    call VecDuplicate(PFg,SolVecb,ierr)

    call PETScOneLevelAssemVec(PFi, PFg, p, e, t, np, ne, nt, nb, amp, dbounds,tempi,tempb)

    call VecAssemblyBegin(PFi,ierr)
    call VecAssemblyBegin(PFg,ierr)
    call VecAssemblyEnd(PFi,ierr)
    call VecAssemblyEnd(PFg,ierr)


END SUBROUTINE GetVecSeqOneLevel


!!!*********************************************************
!!! Subroutine: To construc PETSc Matrix in most general way
!SUBROUTINE GetMatSeqOneLevel(n,m,PetMat, pg, eg, tg, npg, neg, ntg, amp, dbounds, meanc, ierr)
SUBROUTINE GetMatSeqOneLevel(PAii,PAgg,PAig,PAgi, p, e, t, np, ne, nt, nb, dbounds, const_diff, ierr)

#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>
#include <petsc/finclude/petscmat.h>

    Mat              PAii,PAgg,PAig,PAgi
    PetscInt         i,j,ii,jj
    PetscInt         ni,m,nz,one
    PetscScalar      imat
    PetscErrorCode   ierr

    integer :: np, ne, nt, nb
    double precision :: const_diff
    integer, dimension(3,ne) :: e
    integer, dimension(3,nt) :: t
    double precision, dimension(2,np) :: p
    double precision, dimension(2,2) :: dbounds

    ni = np-nb
    nz = 12  !! number of non-zeros per row for matrix pre-allocation
    call MatCreateSeqAIJ(PETSC_COMM_SELF, ni, ni, nz, PETSC_NULL_INTEGER, PAii, ierr)
    call MatCreateSeqAIJ(PETSC_COMM_SELF, nb, nb, nz, PETSC_NULL_INTEGER, PAgg, ierr)
    call MatCreateSeqAIJ(PETSC_COMM_SELF, ni, nb, nz, PETSC_NULL_INTEGER, PAig, ierr)
    call MatCreateSeqAIJ(PETSC_COMM_SELF, nb, ni, nz, PETSC_NULL_INTEGER, PAgi, ierr)

    call PETScOneLevelAssemADVmatrix(PAii,PAgg,PAig,PAgi,p,e,t,np,ne,nt,nb,1,0.0d0,[0.0d0,0.0d0,0.0d0,0.0d0],&
    [0.0d0,0.0d0,0.0d0,0.0d0],0.0d0,[0.0d0,0.0d0,0.0d0],dbounds,0,0)
    call PETScOneLevelAssemDIFmatrix(PAii,PAgg,PAig,PAgi,p,e,t,np,ne,nt,nb,2,const_diff,[0.0d0,0.0d0,0.0d0,0.0d0],&
    [0.0d0,0.0d0,0.0d0,0.0d0], 0.0d0,[0.0d0,0.0d0,0.0d0],dbounds,1,1)

    call MatAssemblyBegin(PAii,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyBegin(PAgg,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyBegin(PAig,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyBegin(PAgi,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyEnd(PAii,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyEnd(PAgg,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyEnd(PAig,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyEnd(PAgi,MAT_FINAL_ASSEMBLY,ierr)


END SUBROUTINE GetMatSeqOneLevel


!!!*********************************************************
SUBROUTINE GetVecSeqTwoLevel(PFi,PFg,SolVeci,SolVecb,tempi,tempb,p,e,t,np,ne,nt,nb,nci,amp,dbounds,ierr)

#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>

    Vec              PFi,PFg  !,PFc
    Vec              SolVeci,SolVecb !,SolVecc
    PetscInt         i,ii
    PetscInt         ni,one
    PetscScalar      ivec
    PetscErrorCode   ierr

    integer :: np, ne, nt, nb, nci
    double precision :: amp
    integer, dimension(3,ne) :: e
    integer, dimension(3,nt) :: t
    double precision, dimension(2,np) :: p
    double precision, dimension(2,2) :: dbounds

    integer, dimension(np-nb) :: tempi
    integer, dimension(nb)    :: tempb
    !!integer, dimension(nci)   :: tempc

    ni = np-nb

    call VecCreateSeq(PETSC_COMM_SELF, ni, PFi, ierr)
    call VecCreateSeq(PETSC_COMM_SELF, nb, PFg, ierr)
    !!call VecCreateSeq(PETSC_COMM_SELF, nci, PFc, ierr)

    call VecDuplicate(PFi,SolVeci,ierr)
    call VecDuplicate(PFg,SolVecb,ierr)
    !!call VecDuplicate(PFc,SolVecc,ierr)

    call PETScTwoLevelAssemVec(PFi, PFg, p, e, t, np, ne, nt, nb, nci,amp,dbounds,tempi,tempb)

    call VecAssemblyBegin(PFi,ierr)
    call VecAssemblyBegin(PFg,ierr)
    !!call VecAssemblyBegin(PFc,ierr)
    call VecAssemblyEnd(PFi,ierr)
    call VecAssemblyEnd(PFg,ierr)
    !!call VecAssemblyEnd(PFc,ierr)


END SUBROUTINE GetVecSeqTwoLevel

!!!*********************************************************
!!! Subroutine: To construc PETSc Matrix in most general way
!SUBROUTINE GetMatSeqOneLevel(n,m,PetMat, pg, eg, tg, npg, neg, ntg, amp, dbounds, meanc, ierr)
SUBROUTINE GetMatSeqTwoLevel(PAmat,PAcc,PAic,PAci,PAir,PAri,PArc,PAcr,p, e, t, &
                             np, ne, nt, nb, nci, dbounds, const_diff, ierr)
           
#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>
#include <petsc/finclude/petscmat.h>

    Mat              PAmat,PAcc,PAic,PAci
    Mat              PAir,PAri,PArc,PAcr
    PetscInt         i,j,ii,jj
    PetscInt         ni,m,nz,one
    PetscErrorCode   ierr

    integer :: np, ne, nt, nb, nci, nc, nr
    double precision :: const_diff
    integer, dimension(3,ne) :: e
    integer, dimension(3,nt) :: t
    double precision, dimension(2,np) :: p
    double precision, dimension(2,2) :: dbounds

    ni = np-nb
    nc = np-nci
    nr = nb-nci

    nz = 12  !! number of non-zeros per row for matrix pre-allocation
    call MatCreateSeqAIJ(PETSC_COMM_SELF, nc, nc, nz, PETSC_NULL_INTEGER, PAmat, ierr)
    call MatCreateSeqAIJ(PETSC_COMM_SELF, nci, nci, nz, PETSC_NULL_INTEGER, PAcc, ierr)
    call MatCreateSeqAIJ(PETSC_COMM_SELF, ni, nci, nz, PETSC_NULL_INTEGER, PAic, ierr)
    call MatCreateSeqAIJ(PETSC_COMM_SELF, nci, ni, nz, PETSC_NULL_INTEGER, PAci, ierr)
    call MatCreateSeqAIJ(PETSC_COMM_SELF, ni, nr, nz, PETSC_NULL_INTEGER, PAir, ierr)
    call MatCreateSeqAIJ(PETSC_COMM_SELF, nr, ni, nz, PETSC_NULL_INTEGER, PAri, ierr)
    call MatCreateSeqAIJ(PETSC_COMM_SELF, nr, nci, nz, PETSC_NULL_INTEGER, PArc, ierr)
    call MatCreateSeqAIJ(PETSC_COMM_SELF, nci, nr, nz, PETSC_NULL_INTEGER, PAcr, ierr)

    call PETScTwoLevelAssemADVmatrix(PAmat,PAcc,PAic,PAci,PAir,PAri,PArc,PAcr,p,e,t,np,ne,nt,nb,nci,1,0.0d0, &
    [0.0d0,0.0d0,0.0d0,0.0d0],[0.0d0,0.0d0,0.0d0,0.0d0],0.0d0,[0.0d0,0.0d0,0.0d0],dbounds,0,0)
    call PETScTwoLevelAssemDIFmatrix(PAmat,PAcc,PAic,PAci,PAir,PAri,PArc,PAcr,p,e,t,np,ne,nt,nb,nci,2,const_diff, &
    [0.0d0,0.0d0,0.0d0,0.0d0],[0.0d0,0.0d0,0.0d0,0.0d0],0.0d0,[0.0d0,0.0d0,0.0d0],dbounds,1,1)

    call MatAssemblyBegin(PAmat,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyBegin(PAcc,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyBegin(PAic,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyBegin(PAci,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyBegin(PAir,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyBegin(PAri,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyBegin(PArc,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyBegin(PAcr,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyEnd(PAmat,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyEnd(PAcc,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyEnd(PAic,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyEnd(PAci,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyEnd(PAir,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyEnd(PAri,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyEnd(PArc,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyEnd(PAcr,MAT_FINAL_ASSEMBLY,ierr)

END SUBROUTINE GetMatSeqTwoLevel


!!!*********************************************************
!!! Subroutine: To construc PETSc Vector in Parallel MPI Form
SUBROUTINE GetVecMPI(n,fvec,PetVec,Solvec,ierr)

#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>

    Vec              PetVec,SolVec
    PetscInt         i,ii
    PetscInt         n,one
    PetscScalar      ivec
    PetscErrorCode   ierr

    double precision, dimension(n) :: fvec

    call VecCreateMPI(PETSC_COMM_WORLD,PETSC_DECIDE,n,PetVec,ierr);

    call VecDuplicate(PetVec,SolVec,ierr)

    one = 1
    do i = 1,n
    ii = i-1
    ivec = fvec(i)
    call VecSetValues(PetVec,one,ii,ivec,INSERT_VALUES,ierr)
    end do

    call VecAssemblyBegin(PetVec,ierr)
    call VecAssemblyEnd(PetVec,ierr)

END SUBROUTINE GetVecMPI


!!*********************************************************
!! Subroutine: To construc PETSc Matrix in Sequential Form
!! Not working : Dec 10,2015
SUBROUTINE GetMatMPI(n,Amat,PetMat,ierr)

#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>
#include <petsc/finclude/petscmat.h>


    Mat              PetMat
    PetscInt         i,j,ii,jj
    PetscInt         n,one
    PetscInt         Istart,Iend
    PetscScalar      imat
    PetscErrorCode   ierr

    double precision, dimension(n,n) :: Amat

    call MatCreateAIJ(PETSC_COMM_WORLD,PETSC_DECIDE,PETSC_DECIDE,&
     & n,n,0,PETSC_NULL_INTEGER,0,PETSC_NULL_INTEGER,PetMat,ierr);

    call MatGetOwnershipRange(PetMat,Istart,Iend,ierr)

    one = 1
    do i = Istart,Iend-1
    do j = Istart,Iend-1
        if (Amat(i,j) .ne. 0) then
            ii = i
            jj = j
            imat = Amat(i,j)
            call MatSetValues(PetMat,one,ii,one,jj,imat,INSERT_VALUES,ierr)
        end if
    end do
    end do

    call MatAssemblyBegin(PetMat,MAT_FINAL_ASSEMBLY,ierr)
    call MatAssemblyEnd(PetMat,MAT_FINAL_ASSEMBLY,ierr)

END SUBROUTINE GetMatMPI

!!!*********************************************************
!!! Subroutine: To construc PETSc Vector in Sequential Form
SUBROUTINE GetVecSeqDummy(n,PetVec,temp1,ierr)

#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>

    Vec              PetVec
    PetscInt         i, n
    PetscErrorCode   ierr

    integer, dimension(n) :: temp1

    call VecCreateSeq(PETSC_COMM_SELF, n, PetVec, ierr)

    do i = 1,n
       temp1(i) = i-1
    end do


END SUBROUTINE GetVecSeqDummy


!!*********************************************************
!! Subroutine : Call PETSc Matrix, Vector and Ksp
!! and solve the linear problem of the form Ax = b
!SUBROUTINE PETScSolver(n, pg, eg, tg, npg, neg, ntg, amp, dbounds, meanc, temp1, temp2)
!
!#include <petsc/finclude/petscsys.h>
!#include <petsc/finclude/petscvec.h>
!#include <petsc/finclude/petscmat.h>
!#include <petsc/finclude/petscksp.h>
!#include <petsc/finclude/petscpc.h>
!
!    Vec              PetVec,SolVec
!    Mat              PetMat
!    KSP              ksp
!    PC               pc
!
!    PetscInt         rank,size
!    PetscBool        flg
!    PetscReal        tol
!    PetscInt         n
!    PetscErrorCode   ierr
!
!    double precision, dimension(n)   :: temp2
!    integer, dimension(n)            :: temp1
!
!    integer :: npg, neg, ntg
!    double precision :: amp, meanc
!    integer, dimension(3,neg) :: eg
!    integer, dimension(3,ntg) :: tg
!    double precision, dimension(2,npg) :: pg
!    double precision, dimension(2,2) :: dbounds
!
!!!----------------------------------------------------------------
!!! PETSc-Initialize
!    call PetscInitialize(PETSC_NULL_CHARACTER,ierr)
!    call MPI_Comm_size(PETSC_COMM_WORLD,size,ierr)
!    call MPI_Comm_rank(PETSC_COMM_WORLD,rank,ierr)
!
!!! PETSc-Hello World
!    WRITE(*,*) 'Hello from PETSc World, rank:',rank, ' of total',size,' processes.'
!
!!!----------------------------------------------------------------
!!!PETSc-Assembled-Vector
!    call GetPetVec(n,PetVec,SolVec,pg,eg,tg,npg,neg,ntg,amp,dbounds,ierr)
!
!!!PETSc-Assembled-Matrix
!    call GetPetMat(n,PetMat, pg, eg, tg, npg, neg, ntg, amp, dbounds, meanc, ierr)
!
!!!PETSc-KSP
!    call PETScKSP(ksp,pc,PetMat,PetVec,Solvec,ierr)
!
!!!----------------------------------------------------------------
!!!PETSc-Output to Fortran Output
!    call VecGetValues(SolVec, n, temp1, temp2, ierr)
!
!!!----------------------------------------------------------------
!!! PETSc-Finalize
!    call VecDestroy(PetVec,ierr)
!    call VecDestroy(SolVec,ierr)
!    Call MatDestroy(PetMat,ierr)
!    Call KspDestroy(ksp,ierr)
!
!    call PetscFinalize(ierr)
!
!END SUBROUTINE PETScSolver
!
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
!
!call PetscFinalize(ierr)
!
!END SUBROUTINE PETScSolverPreAssembled




END MODULE PETScommon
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


