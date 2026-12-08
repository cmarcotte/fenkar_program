MODULE fenkar
	!$ use omp_lib
	IMPLICIT NONE

	! dimension of the state
	! (state arrays are allocated on the heap in main, so no `ulimit -s` change is needed)
	INTEGER, PARAMETER	:: nx = 128
	INTEGER, PARAMETER	:: ny = 128
	INTEGER, PARAMETER	:: nz = 128
	INTEGER, PARAMETER	:: nv = 3

	! spatial discretization (also written to the HDF5 output)
	REAL, PARAMETER		:: dh   = 0.02		! grid spacing [cm]
	REAL, PARAMETER		:: Diff = 0.0011	! diffusivity [cm^2/ms]

	! names of the model parameter vector p(13), in order
	CHARACTER(len=4), PARAMETER :: pnames(13) = [CHARACTER(len=4) :: &
		'tsi', 'tv1m', 'tv2m', 'tvp', 'twm', 'twp', 'td', 'to', 'tr', 'xk', 'uc', 'uv', 'ucsi']

CONTAINS

	FUNCTION H(x,k)RESULT(Hkx)
	! !DESCRIPTION:
	!	This function computes H(k*x) where H is a sigmoid of bias-tanh type
	IMPLICIT NONE
	REAL							:: x, k, Hkx
!	IF ((x < 1.0/k) .AND. (x > -1.0/k)) THEN
!		Hkx = 0.5*(1.0 + tanh(k*x))
!	ELSEIF (x <= -1.0/k) THEN
!		Hkx = 0.0
!	ELSEIF (x >= 1.0/k) THEN
!		Hkx = 1.0
!	ENDIF
	IF (x < 0.0) THEN
		Hkx = 0.0
	ELSEIF (x > 0.0) THEN
		Hkx = 1.0
	ELSEIF (x == 0.0) THEN
		Hkx = 0.5
	ENDIF
	END FUNCTION H

	SUBROUTINE init_state(x, p)
	!$ use omp_lib

	IMPLICIT NONE

	! !ARGUMENTS:
	REAL, INTENT(inout)	:: x(nx,ny,nz,nv)    ! Model state
	REAL, INTENT(in)		:: p(13)
	INTEGER							:: ix,iy,iz,iv
	REAL								:: xx,yy,zz,th,pi

	pi = 4.0*atan(1.0)
	!$omp parallel do collapse(3) private(ix,iy,iz,xx,yy,zz,th)
	DO iz = 1,nz
		DO iy = 1,ny
			DO ix = 1,nx
				zz = real(iz)/real(nz)
				yy = real(iy)/real(ny) - 0.5
				xx = real(ix)/real(nx) - 0.5
				th = ATAN2(yy,xx)
				! cross-stim
				!x(ix,iy,iz,1) = 0.00 + 1.0*H(xx-0.7,10.0)
				!x(ix,iy,iz,2) = 1.00 - 1.0*H(yy-0.3,10.0)
				!x(ix,iy,iz,3) = 1.00 - 1.0*H(zz-0.5,2.0)
				! perturbed from rest
				!x(ix,iy,iz,1) = 0.00 + 0.20*xx + 0.00*yy + 0.00*zz
				!x(ix,iy,iz,2) = 1.00 - 0.00*xx - 0.20*yy - 0.00*zz
				!x(ix,iy,iz,3) = 1.00 - 0.10*xx - 0.10*yy - 0.00*zz
				! something like rotational perturbation from rest?
				x(ix,iy,iz,1)	= cos(0.5*th)**2.0
				x(ix,iy,iz,2)	= 1.0 - 0.50*cos(0.5*th - (pi/3))**2.0
				x(ix,iy,iz,3) = 1.0 - 0.25*cos(0.5*th - (pi/3) + (pi/3)*zz)**2.0
				! archimedean spiral-like init
				!x(ix,iy,iz,1) = ???
				!x(ix,iy,iz,2) = ???
				!x(ix,iy,iz,3) = ???

			END DO
		END DO
	END DO
	!$omp end parallel do

	END SUBROUTINE init_state

	SUBROUTINE read_state(x, FNAME)

	IMPLICIT NONE

	REAL			:: x(nx,ny,nz,nv) ! fields
	CHARACTER(len=36)	:: FNAME

	PRINT *, 'Reading: ', FNAME
	OPEN(99, FILE=FNAME, FORM="unformatted")
	READ(99) x
	CLOSE(99)

	END SUBROUTINE read_state

	SUBROUTINE write_state(x, FNAME)

	IMPLICIT NONE

	REAL			:: x(nx,ny,nz,nv) ! fields
	CHARACTER(len=36)	:: FNAME

	PRINT *, 'Writing: ', FNAME
	OPEN(99, FILE=FNAME, FORM="unformatted")
	WRITE(99) x
	CLOSE(99)

	END SUBROUTINE write_state

	SUBROUTINE write_state_der(x, dxdt, FNAME)

	IMPLICIT NONE

	REAL			:: x(nx,ny,nz,nv) ! fields
	REAL			:: dxdt(nx,ny,nz,nv) ! fields
	CHARACTER(len=36)	:: FNAME

	PRINT *, 'Writing: ', FNAME
	OPEN(99, FILE=FNAME, FORM="unformatted")
	WRITE(99) x, dxdt
	CLOSE(99)

	END SUBROUTINE write_state_der

	SUBROUTINE update_state(x, dxdt, dt)
	IMPLICIT NONE
	REAL, INTENT(in)	:: dxdt(nx,ny,nz,nv)
	REAL, INTENT(inout)	:: x(nx,ny,nz,nv)
	REAL, INTENT(in)	:: dt
	INTEGER	:: ix,iy,iz,iv
	!$omp parallel do collapse(2) private(ix)
	DO iv=1,nv
		DO iz=1,nz
			DO iy=1,ny
				DO ix=1,nx
					x(ix,iy,iz,iv) = x(ix,iy,iz,iv) + dt*dxdt(ix,iy,iz,iv)
				END DO
			END DO
		END DO
	END DO
	!$omp end parallel do
	END SUBROUTINE update_state

	FUNCTION check_state(x, p) RESULT(cont)
		IMPLICIT NONE

	! !ARGUMENTS:
		REAL, INTENT(in)	:: x(nx,ny,nz,nv) ! state
		REAL, INTENT(in)	:: p(13)					! Model parameters
		REAL							:: uv, u
		INTEGER						:: ix,iy,iz
		LOGICAL						:: cont					! whether to continue the sim
		uv = p(12)
		u = 0.0
		!$omp parallel do reduction(max: u)
			DO iz = 1,nz
				DO iy = 1,ny
					DO ix = 1,nx
						u = MAX(x(ix,iy,iz,1), u)
					END DO
				END DO
			END DO
		!$omp end parallel do
		IF (u > uv) THEN
			cont = .TRUE.
		ELSE
			cont = .FALSE.
		END IF
	END FUNCTION check_state

!	SUBROUTINE compute_cores(dxdt, x, p, t)
!
!	REAL, INTENT(in)		:: x(nx,ny,nz,nv)    	! Model state
!	REAL, INTENT(in)		:: dxdt(nx,ny,nz,nv)	! Model derivative
!	REAL                	:: gx(nx,ny,nz,nv,2)	! state gradients
!	REAL, INTENT(in)		:: p(13)
!	REAL								:: t
!	INTEGER							:: ix,iy,iz,iv
!	REAL, INTENT(out) 	:: cores(:)						! cores = (t1,x1,y1,c1,t2,x2,y2,c2,...)
!
!	DO iz = 1,nz
!
!	END DO
!
!	END SUBROUTINE compute_cores

	SUBROUTINE fenkar_dxdt(dxdt, x, p, t)	! Would be nice for (dxdt,x,p,t) signature for varying model params

	! !DESCRIPTION:
	! 	This subroutine computes the time derivative for the Fenton-Karma model.
	!	Loops run iz -> iy -> ix so the innermost loop is contiguous in memory
	!	(Fortran is column-major) and vectorizes; boundary handling is hoisted
	!	out of the inner loop and the Heaviside switches are branch-free.

	IMPLICIT NONE
	REAL, INTENT(out)	:: dxdt(nx,ny,nz,nv)
	REAL, INTENT(in)	:: x(nx,ny,nz,nv)
	REAL, INTENT(in)	:: p(13)
	REAL, INTENT(in)	:: t
	! p = (tsi, tv1m, tv2m, tvp, twm, twp, td, to, tr, xk, uc, uv, ucsi); reciprocals of time constants precomputed
	REAL	:: rtsi, tv1m, tv2m, rtvp, rtwm, rtwp, rtd, rto, rtr, uc, uv, ucsi, D
	REAL	:: u, v, w, hc, hv, hsi, lap(nx)
	INTEGER	:: ix, iy, iz, jm, jp, km, kp
	rtsi=1.0/p(1); tv1m=p(2); tv2m=p(3); rtvp=1.0/p(4); rtwm=1.0/p(5); rtwp=1.0/p(6)
	rtd=1.0/p(7); rto=1.0/p(8); rtr=1.0/p(9); uc=p(11); uv=p(12); ucsi=p(13)
	D = Diff/(dh*dh)	! (cm^2/ms)/(cm^2) = 1/ms
	! NOTE: xk (p(10)) is unused: the Heaviside switch H is a sharp step, H(0) = 0.5.

	! Diffusion uses a simple no-flux condition (homogeneous von Neumann)
	!	du(x=0,L,t)/dx = 0
	! implemented by mirroring the neighbour across the boundary, with no fiber orientation.
	! TODO: add (x,y) fiber orientation with depth z?
	! This impacts the boundary conditions on each z-level:
	!	(n.D.grad(u)) = [n_x,n_y,0]'*D*[u_x,u_y,u_z] = 0, for z=/=za,zb
	!	(n.D.grad(u)) = [0,0,n_z]'*D*[u_x,u_y,u_z] = u_z = 0, for z=za,zb
	! and impacts the diffusion stencil through the depth
	!$omp parallel do collapse(2) private(ix,jm,jp,km,kp,lap,u,v,w,hc,hv,hsi)
	DO iz = 1,nz
		DO iy = 1,ny
			! mirrored (no-flux) neighbours, resolved once per row
			jm = iy-1; IF (iy == 1)  jm = 2
			jp = iy+1; IF (iy == ny) jp = ny-1
			km = iz-1; IF (iz == 1)  km = 2
			kp = iz+1; IF (iz == nz) kp = nz-1
			! x-direction (interior vectorizes; two boundary points scalar)
			IF (nx > 1) THEN
				DO ix = 2,nx-1
					lap(ix) = x(ix-1,iy,iz,1) + x(ix+1,iy,iz,1) - 2.0*x(ix,iy,iz,1)
				END DO
				lap(1)  = 2.0*(x(2,iy,iz,1)    - x(1,iy,iz,1))
				lap(nx) = 2.0*(x(nx-1,iy,iz,1) - x(nx,iy,iz,1))
			ELSE
				lap = 0.0
			END IF
			IF (ny > 1) THEN
				DO ix = 1,nx
					lap(ix) = lap(ix) + x(ix,jm,iz,1) + x(ix,jp,iz,1) - 2.0*x(ix,iy,iz,1)
				END DO
			END IF
			IF (nz > 1) THEN
				DO ix = 1,nx
					lap(ix) = lap(ix) + x(ix,iy,km,1) + x(ix,iy,kp,1) - 2.0*x(ix,iy,iz,1)
				END DO
			END IF
			! reaction terms, branch-free (same Heaviside convention: H(0)=0.5)
			!	dudt = D lap(u) - (Ifi + Iso + Isi),  Istim = 0
			DO ix = 1,nx
				u = x(ix,iy,iz,1); v = x(ix,iy,iz,2); w = x(ix,iy,iz,3)
				hc  = merge(1.0, merge(0.5, 0.0, u == uc),   u > uc)
				hv  = merge(1.0, merge(0.5, 0.0, u == uv),   u > uv)
				hsi = merge(1.0, merge(0.5, 0.0, u == ucsi), u > ucsi)
				dxdt(ix,iy,iz,1) = D*lap(ix) + w*hsi*rtsi - u*(1.0-hc)*rto - hc*rtr &
					+ v*hc*(1.0-u)*(u-uc)*rtd
				dxdt(ix,iy,iz,2) = (1.0-hc)*(1.0-v)/(tv1m*(1.0-hv) + tv2m*hv) - hc*v*rtvp
				dxdt(ix,iy,iz,3) = (1.0-hc)*(1.0-w)*rtwm - hc*w*rtwp
			END DO
		END DO
	END DO
	!$omp end parallel do
	END SUBROUTINE fenkar_dxdt

END MODULE fenkar
