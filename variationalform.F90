module variationalform

implicit none

contains

!!***************************************************************************************
!! The Advection-Diffusion Differential Equation in Weak form 
   subroutine advdiff(integral,u,v,du,dv,dx,ds,x,eq,amp,meanc,omegas,multipliers, &
                      sigma,amps,dbounds,casei,term,ident)

      double precision :: integral, u, v, dx, ds, amp, meanc, gs, gds, fs, gns, cs, sigma
      integer :: eq, term, casei, ident
      double precision, dimension(4) :: omegas, multipliers
      double precision, dimension(3) :: amps
      double precision, dimension(2) :: du, dv, x, bv
      double precision, dimension(2,2) :: dbounds

      SELECT CASE (eq)
         CASE (1)
            call b(bv,x)
!             bv(:) = 0.0d0
            call g(gs,x,dbounds,ident)
            integral = dot_product(bv,du)*v*dx + gs*u*v*ds
         CASE (2)
            call c(cs,x,omegas,multipliers,sigma,amps,casei,meanc,dbounds,term)
            integral = cs*dot_product(du,dv)*dx
         CASE (3)
            call g(gs,x,dbounds,ident)
            call gd(gds,x,ident)
            call f(fs,x,amp)
            call gn(gns,x,dbounds,ident)
            integral = fs*v*dx + (gs*gds - gns)*v*ds
      END SELECT

   end subroutine advdiff

!!***************************************************************************************
!! The Advection/Convection term 
   subroutine b(y,x) 

      double precision, dimension(2) :: x,y

      y(1) = 0.0d0    !Original 1.5d0
      y(2) = 0.0d0

   end subroutine b

!!***************************************************************************************
!! The Conductivity (penalty factor)
   subroutine g(y,x,dbounds,ident) 

      integer :: ident
      double precision, dimension(2) :: x
      double precision :: y
      double precision, dimension(2,2) :: dbounds

    !!Specify the boundaries
      if ((ident .eq. 1) .or. (ident .eq. 2) .or. (ident .eq. 3) .or. (ident .eq. 4)) then
         y = 1.0d50
        !print*, x
        !y = 1E-5
      else
         y = 0.0d0
      endif

   end subroutine g

!!***************************************************************************************
!! The Dirichlet boundary condition
   subroutine gd(y,x,ident) 
    
      integer :: ident
      double precision, dimension(2) :: x
      double precision :: y
       !if (ident .ge. 5) then
       !   y = 0.0d0
       !else
         y = 0.0d0
       !end if


   end subroutine gd

!!***************************************************************************************
!! The Neumann boundary condition
   subroutine gn(y,x,dbounds,ident) 

      integer :: ident
      double precision, dimension(2) :: x
      double precision :: y, eps
      double precision, dimension(2,2) :: dbounds

       !if (ident .eq. 2) then
       !   y = -0.6d0*exp(-100.0d0*(x(2)-1.0d0)**2)
       !else
       !   y = 0.0d0
       !endif
         y = 0.0d0

   end subroutine gn

!!***************************************************************************************
!! The Right-hand force term/source term
   subroutine f(y, x, amp) 

      double precision, dimension(2) :: x, centre
      double precision :: y, amp

      centre(1) = 1.0d0               !Original value 0.25d0
      centre(2) = 2.5d0               !Original value 1.5d0
      !y = amp*exp(-200.0d0*dot_product((x-centre),(x-centre)))
      !y = amp*3.14*3.14*dot_product(COS(3.14*(x-centre)), COS(3.14*(x-centre)))
      !y = 5*pi^2*cos(pi*x(1))*cos(2*pi*x(2));
      !y = -1.0d0/(amp*3.14*3.14)
      y = 5*3.14*3.14*sin(3.14*x(1))*sin(2*3.14*x(2));

   end subroutine f

!!***************************************************************************************
!! The Diffusion coefficient (Random)
   subroutine c(y, x, omegas, multipliers, sigma, xi, casei, meanc, dbounds, term) 

      double precision, dimension(2) :: x, xdash,offsets
      double precision, dimension(4) :: omegas, multipliers
      double precision, dimension(3) :: xi, g
      double precision, dimension(2,2) :: dbounds
      double precision, dimension(20) :: lterms
      double precision :: sigma, y, meanc
      integer :: casei, term

      SELECT CASE (casei)
         CASE (1) ! Deterministic and random variable cases
            y = meanc
         CASE (2) ! MC with trunctaed PCE of lognormal process
            offsets(1) = sum(dbounds(1,:))/2.0d0
            offsets(2) = sum(dbounds(2,:))/2.0d0
            xdash = x-offsets
            g(1) = sigma*multipliers(1)*multipliers(3)*cos(omegas(1)*xdash(1))*cos(omegas(3)*xdash(2))
            g(2) = sigma*multipliers(1)*multipliers(4)*cos(omegas(1)*xdash(1))*sin(omegas(4)*xdash(2))
            g(3) = sigma*multipliers(2)*multipliers(3)*sin(omegas(2)*xdash(1))*cos(omegas(3)*xdash(2))

            lterms(1) = 1.0d0
            lterms(2) = xi(1)*g(1)
            lterms(3) = xi(2)*g(2)
            lterms(4) = xi(3)*g(3)
            lterms(5) = (xi(1)**2 - 1.0d0)*g(1)**2/2.0d0
            lterms(6) = (xi(2)**2 - 1.0d0)*g(2)**2/2.0d0
            lterms(7) = (xi(3)**2 - 1.0d0)*g(3)**2/2.0d0
            lterms(8) = xi(1)*xi(2)*g(1)*g(2)
            lterms(9) = xi(1)*xi(3)*g(1)*g(3)
            lterms(10) = xi(2)*xi(3)*g(2)*g(3)
            lterms(11) = (xi(1)**3 - 3.0d0*xi(1))*g(1)**3/6.0d0
            lterms(12) = (xi(2)**3 - 3.0d0*xi(2))*g(2)**3/6.0d0
            lterms(13) = (xi(3)**3 - 3.0d0*xi(3))*g(3)**3/6.0d0
            lterms(14) = (xi(1)*xi(1)*xi(2) - xi(2))*g(1)**2*g(2)/2.0d0
            lterms(15) = (xi(1)*xi(1)*xi(3) - xi(3))*g(1)**2*g(3)/2.0d0
            lterms(16) = (xi(2)*xi(2)*xi(1) - xi(1))*g(2)**2*g(1)/2.0d0
            lterms(17) = (xi(2)*xi(2)*xi(3) - xi(3))*g(2)**2*g(3)/2.0d0
            lterms(18) = (xi(3)*xi(3)*xi(1) - xi(1))*g(3)**2*g(1)/2.0d0
            lterms(19) = (xi(3)*xi(3)*xi(2) - xi(2))*g(3)**2*g(2)/2.0d0
            lterms(20) = xi(1)*xi(2)*xi(3)*g(1)*g(2)*g(3)

            y = meanc*sum(lterms)
!           y = meanc*exp(-0.5d0*sum(g**2))*exp(xi(1)*g(1) + xi(2)*g(2) + xi(3)*g(3)) ! for exact lognormal process

         CASE (3) ! Trunctaed PCE of lognormal process
            offsets(1) = sum(dbounds(1,:))/2.0d0
            offsets(2) = sum(dbounds(2,:))/2.0d0
            xdash = x-offsets
            g(1) = sigma*multipliers(1)*multipliers(3)*cos(omegas(1)*xdash(1))*cos(omegas(3)*xdash(2))
            g(2) = sigma*multipliers(1)*multipliers(4)*cos(omegas(1)*xdash(1))*sin(omegas(4)*xdash(2))
            g(3) = sigma*multipliers(2)*multipliers(3)*sin(omegas(2)*xdash(1))*cos(omegas(3)*xdash(2))

            SELECT CASE (term)
               CASE (1)
                  y = 1.0d0
               CASE (2)
                  y = g(1)
               CASE (3)
                  y = g(2)
               CASE (4)
                  y = g(3)
               CASE (5)
                  y = sqrt(2.0d0)*g(1)**2/2.0d0
               CASE (6)
                  y = sqrt(2.0d0)*g(2)**2/2.0d0
               CASE (7)
                  y = sqrt(2.0d0)*g(3)**2/2.0d0
               CASE (8)
                  y = g(1)*g(2)
               CASE (9)
                  y = g(1)*g(3)
               CASE (10)
                  y = g(2)*g(3)
               CASE (11)
                  y = sqrt(6.0d0)*g(1)**3/6.0d0
               CASE (12)
                  y = sqrt(6.0d0)*g(2)**3/6.0d0
               CASE (13)
                  y = sqrt(6.0d0)*g(3)**3/6.0d0
               CASE (14)
                  y = sqrt(2.0d0)*g(1)**2*g(2)/2.0d0
               CASE (15)
                  y = sqrt(2.0d0)*g(1)**2*g(3)/2.0d0
               CASE (16)
                  y = sqrt(2.0d0)*g(2)**2*g(1)/2.0d0
               CASE (17)
                  y = sqrt(2.0d0)*g(2)**2*g(3)/2.0d0
               CASE (18)
                  y = sqrt(2.0d0)*g(3)**2*g(1)/2.0d0
               CASE (19)
                  y = sqrt(2.0d0)*g(3)**2*g(2)/2.0d0
               CASE (20)
                  y = g(1)*g(2)*g(3)
            END SELECT
            y = meanc*y
      END SELECT

   end subroutine c

end module variationalform
!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%END%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%