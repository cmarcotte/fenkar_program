PROGRAM main

!$ use omp_lib
USE fenkar
USE fenkar_h5

IMPLICIT NONE

	REAL							:: dt, TT, t0, interval	! time-step, time span, initial time, write interval [ms]
	REAL							:: t		! current time
	INTEGER						:: it, Nt, wt	! iteration, time-steps, write interval
	INTEGER						:: ios			! I/O status
	CHARACTER(len=32)			:: arg			! command-line argument (write interval, ms)
	REAL, ALLOCATABLE			:: dxdt(:,:,:,:), x(:,:,:,:) ! fields (heap: no stack-size limit)
	CHARACTER(len=64)			:: FOUT	! HDF5 output file (one per run)
	CHARACTER(len=36)			:: FINIT
	REAL							:: p(13)	! parameter vector
	INTEGER						:: ix, iy, iz	! iteration
	LOGICAL						:: cont

	! set time step, time interval, and initial time
	dt = 0.01	! [ms]
	TT = 10000.0
	t0 = 0.00

	! set number of time-steps
	Nt = Int(ceiling(TT/dt))	! Use Ceil because dt_true < dt_in is okay, dt_true > dt_in is not
	dt = TT/Nt								! update dt_in <- dt_true
	! write interval [ms]: command-line argument 1, default 5.0
	interval = 5.0
	CALL GET_COMMAND_ARGUMENT(1, arg)
	IF (LEN_TRIM(arg) .GT. 0) THEN
		READ(arg, *, IOSTAT=ios) interval
		IF (ios .NE. 0) THEN
			PRINT *, 'Could not parse interval ''', TRIM(arg), '''; using 5.0 ms'
			interval = 5.0
		END IF
	END IF
	wt = Int(ceiling(interval/dt))	! wt*dt == time interval

	! print out how large the system is and how long we're integrating
	!PRINT *, 'Domain is: (', nx, ', ', ny, ', ', nz, '), Timespan: ', TT, ', timestep: ', dt

	! set initial conditions for x and t, set dxdt to zero
	ALLOCATE(x(nx,ny,nz,nv), dxdt(nx,ny,nz,nv))
	dxdt(:,:,:,:) = 0.0
! p = (/  tsi, tv1m, tv2m,  tvp,  twm,   twp,   td,   to,   tr,   xk,   uc,   uv, ucsi /)
!	p = (/ 30.0, 50.0, 19.6, 3.33, 41.0, 471.0, 0.25, 12.5, 33.0, 10.0, 0.13, 0.04, 0.85 /)
! set_05:
	p = (/ 29.0, 12.0,  2.0,  3.3,100.0,1000.0, 0.36,  5.0, 33.0, 15.0, 0.13, 0.04, 0.7 /)
  t = t0

	WRITE (FINIT, '(A13,I3,A1,I3,A1,I3,A1,A4,A4)') './out/fenkar_', nx, '_', ny, '_', nz, '_', 'init', '.dat' ! 6+7+4+1+4+1+4+1+4+4=36
	!CALL read_state(x, FINIT)
	CALL init_state(x,p)

	! one HDF5 file per run, holding all parameters and every frame
	WRITE (FOUT, '(A,I0,A,I0,A,I0,A)') './out/fenkar_', nx, '_', ny, '_', nz, '.h5'
	PRINT *, 'Writing: ', TRIM(FOUT)
	CALL h5_run_open(TRIM(FOUT), p, dt, wt*dt, wt, TT, t0)

	it=0
	cont = .TRUE.				! continue unless check_state says otherwise

	! temporal loop goes here; this is serial (parallel-in-time solvers are a research project)
	DO it=1,Nt

		! evaluate update
		CALL fenkar_dxdt(dxdt, x, p, t)		! compute time derivative

		IF (mod(it,wt).EQ.0) THEN
			! print progress
			PRINT * , 't=', t!, 't+dt=', t+dt, ' (it-1)*dt=', (it-1)*dt

			CALL h5_run_append(x, dxdt, t)		! append frame to the run's HDF5 file

			cont = check_state(x, p)
		END IF
		IF (cont.EQV..FALSE.) exit

		! update state and time
		CALL update_state(x, dxdt, dt) 		!x = x + dxdt*dt
		t = it*dt 				!t + dt

	END DO
	! ending clean up
	CALL h5_run_close()

END PROGRAM main
