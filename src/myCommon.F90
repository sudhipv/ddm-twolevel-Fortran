!! This MODULE is a part of HPSFEM package : Ajit Desai : July 2015
!! This is the common MODULE contains various subrountines orther than common.f90 
!! This is mainly written to solve coarse problem so contians additional subroutines 
!! If you want to include any other subroutines, then this is the place to add
!!-----------------------------------------------------------------------------------

MODULE myCommon

USE common

IMPLICIT NONE

CONTAINS

!!*********************************************************
!! Subroutine to solve linear system with serial PCGM with 
!! user defined preconditioner 

SUBROUTINE pcgmSerial(n,A,U,F,maxiter,tol,Minv)

integer :: n,maxiter
double precision :: tol
double precision :: A(n,n),F(n),U(n)

integer :: i
double precision :: rho_next,rho_curr, alpha, beta, err, norm1
double precision :: r(n),p(n),q(n),z(n),Minv(n,n)

U(:) = 0.0d0   !Initial guess 

!call multiply(A,U,r,n,n,1)
r = F

call multiply(Minv,r,z,n,n,1)

p = z
rho_next = dot_product(r,z)

do i = 1,maxiter
call multiply(A,p,q,n,n,1)
rho_curr = rho_next
alpha = rho_curr/dot_product(q,p)
err = alpha*alpha*dot_product(p,p)/dot_product(U,U)
U = U + alpha*p
r = r - alpha*q
print*, 'iteration # ', i, ', relative error of ', err
if (err .lt. tol) exit
call multiply(Minv,r,z,n,n,1)
rho_next = dot_product(r,z)
beta = rho_next/rho_curr
p = z + beta*p
end do

END SUBROUTINE pcgmSerial


!!*********************************************************
!! Subroutine
SUBROUTINE readmeshdimG(np,ne,nt,extension)

integer :: np, ne, nt
character(len=255) :: filename,extension

filename = 'meshdim' // trim(extension) // '.dat'
open(unit=1,file=filename,status='old')
read(1,*) np, ne, nt
close(1)

END SUBROUTINE readmeshdimG


SUBROUTINE readmeshdataG(p,e,t,np,ne,nt,extension)

integer :: np, ne, nt
double precision, dimension(2,np) :: p
integer, dimension(3,ne) :: e
integer, dimension(3,nt) :: t
integer :: i
character(len=255) :: extension, filename

filename = 'points' // trim(extension) // '.dat'
open(unit=1,file=filename,status='old')
do i = 1,np
read(unit=1,fmt=*) p(:,i)
end do
close(1)

filename = 'edges' // trim(extension) // '.dat'
open(unit=1,file=filename,status='old')
do i = 1,ne
read(unit=1,fmt=*) e(:,i)
end do
close(1)

filename = 'triangles' // trim(extension) // '.dat'
open(unit=1,file=filename,status='old')
do i = 1,nt
read(unit=1,fmt=*) t(:,i)
end do
close(1)

END SUBROUTINE readmeshdataG


!!*********************************************************
!! Subroutine
SUBROUTINE getBDM(pid, nb, Dmat)

    CHARACTER(len=255) :: extension, filename, str1

    INTEGER :: npg,neg,ntg,nbg,ndom,np,ne,nt,nb
    INTEGER :: i, j, k, Ri, Rj, Ri2, Rj2, pid
    INTEGER, DIMENSION(:), ALLOCATABLE :: GlobalBN, bnodes12, bnodes13

    DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: CountR
    DOUBLE PRECISION, DIMENSION(:,:) :: Dmat


    open(unit=1,file='meshdim.dat',status='old')
    read(unit=1,fmt='(5I8)') npg, neg, ntg, nbg, ndom
    close(1)

    ALLOCATE(GlobalBN(nbg),CountR(nbg))
    open(unit=1,file='boundary_nodes.dat',status='old')
    READ(1,*) GlobalBN
    close(1)

    CountR(:) = 0.0d0
    DO k = 1,ndom
    CALL int2str(extension,k,4)
    extension = trim(extension)
    CALL readmeshdim(np,ne,nt,nb,extension)
    ALLOCATE(bnodes12(nb))

    CALL int2str(str1,k,4)
    str1 = 'nbnodes' // trim(str1) // '.dat'  ! changing from nbnodes to nodes wont work
    OPEN(unit=1,file=str1,status='old')       ! Need to confirm this change
    READ(1,*) bnodes12                        ! Date Feb 1, 2014
    CLOSE(1)

    DO i = 1,nbg
       Ri = GlobalBN(i)
       DO j = 1,nb
          Rj = bnodes12(j)
          IF (Ri == Rj) THEN
             CountR(i) = CountR(i) + 1
          END IF
       END DO
    END DO

    DEALLOCATE(bnodes12)
    END DO

    CALL int2str(extension,pid+1,4)
    extension = trim(extension)
    CALL readmeshdim(np,ne,nt,nb,extension)
    ALLOCATE(bnodes13(nb))

    CALL int2str(str1,pid+1,4)
    str1 = 'nbnodes' // trim(str1) // '.dat'
    OPEN(unit=1,file=str1,status='old')
    READ(1,*) bnodes13
    CLOSE(1)

    Dmat(:,:) = 0.0d0

    Do i = 1,nb
       Ri2 = bnodes13(i)
       DO j = 1,nbg
          Rj2 = GlobalBN(j)
          IF (Ri2 == Rj2) THEN
             Dmat(i,i) = 1/CountR(j)
          END IF
       END DO
    END DO

    DEALLOCATE(bnodes13, GlobalBN, CountR)

END SUBROUTINE getBDM


!!*********************************************************
!! Subroutine
SUBROUTINE getRM(pid, nbg, nb, Rmat2)

    CHARACTER(len=255) :: extension, filename, str1

    INTEGER :: nbg, nb
    INTEGER :: i, j, Ri, Rj, pid
    INTEGER, DIMENSION(:), ALLOCATABLE :: GlobalBN, bnodes12

    DOUBLE PRECISION, DIMENSION(:,:) :: Rmat2

    ALLOCATE(GlobalBN(nbg), bnodes12(nb))
    OPEN(unit=1,file='boundary_nodes.dat',status='old')
    READ(1,*) GlobalBN
    CLOSE(1)

    CALL int2str(str1,pid+1,4)
    str1 = 'nbnodes' // trim(str1) // '.dat'
    OPEN(unit=1,file=str1,status='old')
    READ(1,*) bnodes12
    CLOSE(1)

    Rmat2(:,:) = 0.0d0

    DO i = 1,nb
       Ri = bnodes12(i)
       DO j = 1,nbg
          Rj = GlobalBN(j)
          IF (Ri == Rj) THEN
             Rmat2(i,j) = 1
          END IF
       END DO
    END DO

    DEALLOCATE(bnodes12, GlobalBN)

END SUBROUTINE getRM


!!*********************************************************
!! Subroutine
SUBROUTINE getRcS(pid, nb, nci, RcSmat)

    CHARACTER(len=255) :: str1 !,extension, filename, 

    INTEGER :: nb,nci
    INTEGER :: i, j, Ri, Rj, pid
    INTEGER, DIMENSION(:), ALLOCATABLE :: cnode12, bnodes12
    DOUBLE PRECISION, DIMENSION(:,:) :: RcSmat

    ALLOCATE(cnode12(nci), bnodes12(nb))

    call int2str(str1,pid+1,4)
    str1 = 'cnodes' // trim(str1) // '.dat'
    open(unit=1,file=str1,status='old')
    READ(1,*) cnode12
    close(1)

    CALL int2str(str1,pid+1,4)
    str1 = 'nbnodes' // trim(str1) // '.dat'
    open(unit=2,file=str1,status='old')
    READ(2,*) bnodes12
    close(2)

    RcSmat(:,:) = 0.0d0

    Do i = 1,nci
       Ri = cnode12(i)
       DO j = 1,nb
          Rj = bnodes12(j)
          IF (Ri == Rj) THEN
             RcSmat(i,j) = 1
          END IF
       END DO
    END DO

    !open(unit=2,file='RcSmat.dat',status='replace')
    !write(2,'(1f8.3)') RcSmat
    !close(2)

    DEALLOCATE(cnode12, bnodes12)

END SUBROUTINE getRcS


!!*********************************************************
!! Subroutine
SUBROUTINE getRrS(pid, nb, nri, RrSmat)

    CHARACTER(len=255) :: str1 !,extension, filename, 

    INTEGER :: nb,nri
    INTEGER :: i, j, Ri, Rj, pid
    INTEGER, DIMENSION(:), ALLOCATABLE :: rnode12, bnodes12
    DOUBLE PRECISION, DIMENSION(:,:) :: RrSmat

    ALLOCATE(rnode12(nri), bnodes12(nb))

    call int2str(str1,pid+1,4)
    str1 = 'rnodes' // trim(str1) // '.dat'
    open(unit=1,file=str1,status='old')
    READ(1,*) rnode12
    close(1)

    CALL int2str(str1,pid+1,4)
    str1 = 'nbnodes' // trim(str1) // '.dat'
    open(unit=2,file=str1,status='old')
    READ(2,*) bnodes12
    close(2)

    RrSmat(:,:) = 0.0d0
    !open(unit=2,file='RrSmat.dat',status='replace')

    Do i = 1,nri
       Ri = rnode12(i)
       DO j = 1,nb
          Rj = bnodes12(j)
          IF (Ri == Rj) THEN
             RrSmat(i,j) = 1
          END IF
    !      write(2,'(1f8.3)',advance="no") RrSmat(i,j)
       END DO
    END DO

    !open(unit=2,file='RrSmat.dat',status='replace')
    !write(2,'(1f8.3)') RrSmat
    !close(2)

    DEALLOCATE(rnode12, bnodes12)

END SUBROUTINE getRrS


!!*********************************************************
!! Subroutine
SUBROUTINE getBcS(pid, nci, nbgc, BcSmat)

    CHARACTER(len=255) :: str1 !,extension, filename

    INTEGER :: nci,nbgc
    INTEGER :: i, j, Ri, Rj, pid
    INTEGER, DIMENSION(:), ALLOCATABLE :: cnode12, GlobalCN

    DOUBLE PRECISION, DIMENSION(:,:) :: BcSmat
    !open(unit=1,file='nbgc.dat',status='old')
    !READ(1,*) nbgc
    !close(1)

    ALLOCATE(GlobalCN(nbgc))
    open(unit=2,file='corner_nodes.dat',status='old')
    read(2,*) GlobalCN
    close(2)

    ALLOCATE(cnode12(nci))
    call int2str(str1,pid+1,4)
    str1 = 'cnodes' // trim(str1) // '.dat'
    open(unit=2,file=str1,status='old')
    READ(2,*) cnode12
    close(2)

    BcSmat(:,:) = 0.0d0

    Do i = 1,nci
       Ri = cnode12(i)
       DO j = 1,nbgc
          Rj = GlobalCN(j)
          IF (Ri == Rj) THEN
          BcSmat(i,j) = 1
          END IF
       END DO
    END DO

    DEALLOCATE(cnode12, GlobalCN)

END SUBROUTINE getBcS


!!*********************************************************
!! Subroutine
SUBROUTINE getBrS(pid, nri, nbgr, BrSmat)

    CHARACTER(len=255) :: str1             !!extension, filename

    INTEGER :: nri, nbgr
    INTEGER :: i, j, Ri, Rj, Rc, pid
    INTEGER, DIMENSION(:), ALLOCATABLE :: rnode12, GlobalRN, BrSmatCount2
    DOUBLE PRECISION, DIMENSION(:,:) :: BrSmat

    ALLOCATE(BrSmatCount2(nbgr),GlobalRN(nbgr))
    open(unit=2,file='remaining_nodes.dat',status='old')
    read(2,*) GlobalRN
    close(2)

    open(unit=3,file='final_count.dat',status='old')
    read(3,*) BrSmatCount2
    close(3)

    BrSmat(:,:) = 0.0d0

    ALLOCATE(rnode12(nri))
    call int2str(str1,pid+1,4)
    str1 = 'rnodes' // trim(str1) // '.dat'
    open(unit=2,file=str1,status='old')
    READ(2,*) rnode12
    close(2)

    Do i = 1,nri
        Ri = rnode12(i)
        DO j = 1,nbgr
            Rj = GlobalRN(j)
            Rc = BrSmatCount2(j)
            IF ((Ri == Rj) .AND. (Rc == (pid+1))) THEN
                BrSmat(i,j) = 1
            ELSEIF ((Ri == Rj) .AND. (Rc /= (pid+1))) THEN
                BrSmat(i,j) = -1
            ELSE
                BrSmat(i,j) = 0.0d0
            END IF
        END DO
    END DO

    !!write(*,*) BrSmat
    DEALLOCATE(rnode12, GlobalRN, BrSmatCount2)

END SUBROUTINE getBrS


!!*********************************************************
!! Subroutine
SUBROUTINE getDrS(pid, nbgr, nri, DrSmat)

    CHARACTER(len=255) :: extension, filename, str1

    INTEGER :: npg,neg,ntg,nbg,ndom, nbgr, nri, nci2, nri2  !!,np,ne,nt,nb
    INTEGER :: i, j, k, Ri, Rj, Ri2, Rj2, pid
    INTEGER, DIMENSION(:), ALLOCATABLE :: GlobalRN, rnode12, rnode13

    DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: CountR2
    DOUBLE PRECISION, DIMENSION(:,:) :: DrSmat


    open(unit=1,file='meshdim.dat',status='old')
    read(unit=1,fmt='(5I8)') npg, neg, ntg, nbg, ndom
    close(1)

    ALLOCATE(GlobalRN(nbgr),CountR2(nbgr))
    open(unit=1,file='remaining_nodes.dat',status='old')
    READ(1,*) GlobalRN
    close(1)

    CountR2(:) = 0.0d0
    DO k = 1,ndom
    CALL int2str(extension,k,4)
    extension = trim(extension)
    call readcrdim(nci2,nri2,extension)
    ALLOCATE(rnode12(nri2))

    call int2str(str1,k,4)
    str1 = 'rnodes' // trim(str1) // '.dat'
    open(unit=2,file=str1,status='old')
    READ(2,*) rnode12
    close(2)

    DO i = 1,nbgr
        Ri = GlobalRN(i)
            DO j = 1,nri2
            Rj = rnode12(j)
            IF (Ri == Rj) THEN
                CountR2(i) = CountR2(i) + 1
            END IF
        END DO
    END DO

    DEALLOCATE(rnode12)
    END DO

    ALLOCATE(rnode13(nri))
    call int2str(str1,pid+1,4)
    str1 = 'rnodes' // trim(str1) // '.dat'
    open(unit=2,file=str1,status='old')
    READ(2,*) rnode13
    close(2)

    DrSmat(:,:) = 0.0d0

    Do i = 1,nri
        Ri2 = rnode13(i)
            DO j = 1,nbgr
            Rj2 = GlobalRN(j)
            IF (Ri2 == Rj2) THEN
                DrSmat(i,i) = 1/CountR2(j);
            END IF
        END DO
    END DO

    DEALLOCATE(rnode13, GlobalRN, CountR2)

END SUBROUTINE getDrS


!!*********************************************************
!! Subroutine
SUBROUTINE construct_colnUiUr2(pid,np,nb,npg,nri,UiS,UrS,U_gi)

    character(len=255) :: str1
    integer :: i, j, pid, temp1, np, nb, npg, nri, nci, npi
    double precision, dimension(npg) :: U_gi
    double precision, dimension(np-nb) :: UiS
    double precision, dimension(nri) :: UrS
    INTEGER, DIMENSION(:), ALLOCATABLE :: temp2

    npi = np - nb ! size(UiS)
    ALLOCATE(temp2(np))
    call int2str(str1,pid+1,4)
    str1 = 'nodes' // trim(str1) // '.dat'
    open(unit=1,file=str1,status='old')
    read(1,*) temp2
    close(1)

    U_gi(:) = 0.0d0

    do i = 1,npi
        U_gi(temp2(i)) = UiS(i)
    End Do
    do j = 1,nri
        U_gi(temp2(npi+j)) =(0.5d0)*UrS(j)
    End Do

END SUBROUTINE construct_colnUiUr2

!!*********************************************************
!! Subroutine
SUBROUTINE construct_colnUc(Uc,U)

    character(len=255) :: str1
    integer :: nbgc, i, temp1
    double precision, dimension(:) :: Uc, U

    nbgc = size(Uc)
    str1 = 'corner_nodes.dat'
    open(unit=1,file=str1,status='old')

    do i = 1,nbgc
    read(unit=1,fmt=*) temp1
    U(temp1) = Uc(i)
    end do
    close(1)

END SUBROUTINE construct_colnUc

!!*********************************************************
!! Subroutine
subroutine readcrdim(nci,nri,extension)

    integer :: nci, nri
    character(len=255) :: filename,extension

    filename = 'dimcrn' // trim(extension) // '.dat'
    open(unit=1,file=filename,status='old')
    read(1,*) nci, nri
    close(1)

end subroutine readcrdim


!!*********************************************************
!! Subroutine
subroutine readgcrdim(nbgc,nbgr)
    integer :: nbgc, nbgr

    open(unit=1,file='nbgc.dat',status='old')
    READ(1,*) nbgc
    close(1)

    open(unit=2,file='nbgr.dat',status='old')
    READ(2,*) nbgr
    close(2)
end subroutine readgcrdim


END MODULE myCommon
!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%