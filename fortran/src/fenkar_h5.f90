MODULE fenkar_h5
	! HDF5 output for the Fenton-Karma solver: one file per run.
	!
	! File layout (dimensions as seen from Fortran / Julia; C/Python see them reversed):
	!	/x       REAL(nx,ny,nz,nv,nframes)  state (u,v,w), one frame per write interval
	!	/dxdt    REAL(nx,ny,nz,nv,nframes)  time derivative at the same instants
	!	/t       REAL(nframes)               model time of each frame [ms]
	!	/params  group; attributes hold every model and numerical parameter:
	!	         model:     tsi tv1m tv2m tvp twm twp td to tr xk uc uv ucsi, and p(13) as `p`
	!	         numerics:  dt, dt_write, write_every, TT, t0, dx, D, nx, ny, nz, nv
	!
	! Frames are appended along the last (unlimited) dimension, one chunk per frame,
	! compressed with shuffle + deflate(4), and the file is flushed after every frame
	! so partial runs remain readable.

	USE hdf5
	USE fenkar, ONLY: nx, ny, nz, nv, dh, Diff, pnames
	IMPLICIT NONE
	PRIVATE
	PUBLIC :: h5_run_open, h5_run_append, h5_run_close

	INTEGER(HID_T)		:: file_id, dset_x, dset_dxdt, dset_t
	INTEGER(HSIZE_T)	:: nframes = 0

CONTAINS

	SUBROUTINE check(err, what)
		INTEGER, INTENT(in)				:: err
		CHARACTER(len=*), INTENT(in)	:: what
		IF (err < 0) THEN
			PRINT *, 'HDF5 error in ', what
			ERROR STOP 1
		END IF
	END SUBROUTINE check

	! --- scalar/vector/string attributes on an open object ----------------------

	SUBROUTINE attr_real(loc, name, val)
		INTEGER(HID_T), INTENT(in)		:: loc
		CHARACTER(len=*), INTENT(in)	:: name
		REAL, INTENT(in)				:: val
		INTEGER(HID_T)		:: space, attr
		INTEGER(HSIZE_T)	:: dims(1) = [1]
		INTEGER				:: err
		CALL h5screate_f(H5S_SCALAR_F, space, err);							CALL check(err, name)
		CALL h5acreate_f(loc, name, H5T_NATIVE_REAL, space, attr, err);		CALL check(err, name)
		CALL h5awrite_f(attr, H5T_NATIVE_REAL, val, dims, err);				CALL check(err, name)
		CALL h5aclose_f(attr, err); CALL h5sclose_f(space, err)
	END SUBROUTINE attr_real

	SUBROUTINE attr_int(loc, name, val)
		INTEGER(HID_T), INTENT(in)		:: loc
		CHARACTER(len=*), INTENT(in)	:: name
		INTEGER, INTENT(in)				:: val
		INTEGER(HID_T)		:: space, attr
		INTEGER(HSIZE_T)	:: dims(1) = [1]
		INTEGER				:: err
		CALL h5screate_f(H5S_SCALAR_F, space, err);							CALL check(err, name)
		CALL h5acreate_f(loc, name, H5T_NATIVE_INTEGER, space, attr, err);	CALL check(err, name)
		CALL h5awrite_f(attr, H5T_NATIVE_INTEGER, val, dims, err);			CALL check(err, name)
		CALL h5aclose_f(attr, err); CALL h5sclose_f(space, err)
	END SUBROUTINE attr_int

	SUBROUTINE attr_real_vec(loc, name, val)
		INTEGER(HID_T), INTENT(in)		:: loc
		CHARACTER(len=*), INTENT(in)	:: name
		REAL, INTENT(in)				:: val(:)
		INTEGER(HID_T)		:: space, attr
		INTEGER(HSIZE_T)	:: dims(1)
		INTEGER				:: err
		dims(1) = SIZE(val)
		CALL h5screate_simple_f(1, dims, space, err);						CALL check(err, name)
		CALL h5acreate_f(loc, name, H5T_NATIVE_REAL, space, attr, err);		CALL check(err, name)
		CALL h5awrite_f(attr, H5T_NATIVE_REAL, val, dims, err);				CALL check(err, name)
		CALL h5aclose_f(attr, err); CALL h5sclose_f(space, err)
	END SUBROUTINE attr_real_vec

	SUBROUTINE attr_str(loc, name, val)
		INTEGER(HID_T), INTENT(in)		:: loc
		CHARACTER(len=*), INTENT(in)	:: name, val
		INTEGER(HID_T)		:: space, attr, strtype
		INTEGER(HSIZE_T)	:: dims(1) = [1]
		INTEGER				:: err
		CALL h5tcopy_f(H5T_NATIVE_CHARACTER, strtype, err);					CALL check(err, name)
		CALL h5tset_size_f(strtype, INT(MAX(LEN(val),1), SIZE_T), err);	CALL check(err, name)
		CALL h5screate_f(H5S_SCALAR_F, space, err);							CALL check(err, name)
		CALL h5acreate_f(loc, name, strtype, space, attr, err);				CALL check(err, name)
		CALL h5awrite_f(attr, strtype, val, dims, err);						CALL check(err, name)
		CALL h5aclose_f(attr, err); CALL h5sclose_f(space, err); CALL h5tclose_f(strtype, err)
	END SUBROUTINE attr_str

	! --- extendible dataset with one chunk per frame -----------------------------

	SUBROUTINE create_series(name, rank, frame_dims, desc, dset)
		CHARACTER(len=*), INTENT(in)	:: name, desc
		INTEGER, INTENT(in)				:: rank			! rank including the frame dimension
		INTEGER(HSIZE_T), INTENT(in)	:: frame_dims(:)	! rank-1 spatial dims
		INTEGER(HID_T), INTENT(out)		:: dset
		INTEGER(HSIZE_T)	:: dims(rank), maxdims(rank), chunk(rank)
		INTEGER(HID_T)		:: space, plist
		INTEGER				:: err
		dims(1:rank-1)    = frame_dims;	dims(rank)    = 0
		maxdims(1:rank-1) = frame_dims;	maxdims(rank) = H5S_UNLIMITED_F
		chunk(1:rank-1)   = frame_dims;	chunk(rank)   = 1
		CALL h5screate_simple_f(rank, dims, space, err, maxdims);			CALL check(err, name)
		CALL h5pcreate_f(H5P_DATASET_CREATE_F, plist, err);				CALL check(err, name)
		CALL h5pset_chunk_f(plist, rank, chunk, err);						CALL check(err, name)
		CALL h5pset_shuffle_f(plist, err);								CALL check(err, name)
		CALL h5pset_deflate_f(plist, 4, err);							CALL check(err, name)
		CALL h5dcreate_f(file_id, name, H5T_NATIVE_REAL, space, dset, err, plist); CALL check(err, name)
		CALL attr_str(dset, 'description', desc)
		CALL h5pclose_f(plist, err); CALL h5sclose_f(space, err)
	END SUBROUTINE create_series

	! append one frame (buf holds PRODUCT(frame_dims) reals) at index nframes+1
	SUBROUTINE append_frame(dset, rank, frame_dims, buf, name)
		INTEGER(HID_T), INTENT(in)		:: dset
		INTEGER, INTENT(in)				:: rank
		INTEGER(HSIZE_T), INTENT(in)	:: frame_dims(:)
		REAL, INTENT(in)				:: buf(*)
		CHARACTER(len=*), INTENT(in)	:: name
		INTEGER(HSIZE_T)	:: newdims(rank), offset(rank), count(rank)
		INTEGER(HID_T)		:: fspace, mspace
		INTEGER				:: err
		newdims(1:rank-1) = frame_dims;	newdims(rank) = nframes + 1
		offset = 0;						offset(rank)  = nframes
		count(1:rank-1)   = frame_dims;	count(rank)   = 1
		CALL h5dset_extent_f(dset, newdims, err);							CALL check(err, name)
		CALL h5dget_space_f(dset, fspace, err);								CALL check(err, name)
		CALL h5sselect_hyperslab_f(fspace, H5S_SELECT_SET_F, offset, count, err); CALL check(err, name)
		CALL h5screate_simple_f(rank, count, mspace, err);					CALL check(err, name)
		CALL h5dwrite_f(dset, H5T_NATIVE_REAL, buf, count, err, mspace, fspace); CALL check(err, name)
		CALL h5sclose_f(mspace, err); CALL h5sclose_f(fspace, err)
	END SUBROUTINE append_frame

	! --- public API ---------------------------------------------------------------

	SUBROUTINE h5_run_open(fname, p, dt, dt_write, write_every, TT, t0)
		CHARACTER(len=*), INTENT(in)	:: fname
		REAL, INTENT(in)				:: p(13), dt, dt_write, TT, t0
		INTEGER, INTENT(in)				:: write_every
		INTEGER(HID_T)	:: grp
		INTEGER			:: err, i
		INTEGER(HSIZE_T), PARAMETER :: fdims(4) = [INT(nx,HSIZE_T), INT(ny,HSIZE_T), INT(nz,HSIZE_T), INT(nv,HSIZE_T)]
		INTEGER(HSIZE_T), PARAMETER :: tdims(0) = [INTEGER(HSIZE_T) ::]

		CALL h5open_f(err);											CALL check(err, 'h5open')
		CALL h5fcreate_f(fname, H5F_ACC_TRUNC_F, file_id, err);		CALL check(err, fname)
		nframes = 0

		! parameters
		CALL h5gcreate_f(file_id, 'params', grp, err);				CALL check(err, 'params')
		DO i = 1, 13
			CALL attr_real(grp, TRIM(pnames(i)), p(i))
		END DO
		CALL attr_real_vec(grp, 'p', p)
		CALL attr_str(grp, 'p_names', 'tsi tv1m tv2m tvp twm twp td to tr xk uc uv ucsi')
		CALL attr_real(grp, 'dt', dt)					! integration time step [ms]
		CALL attr_real(grp, 'dt_write', dt_write)		! time between frames [ms]
		CALL attr_int (grp, 'write_every', write_every)	! integration steps between frames
		CALL attr_real(grp, 'TT', TT)					! requested integration time [ms]
		CALL attr_real(grp, 't0', t0)					! initial time [ms]
		CALL attr_real(grp, 'dx', dh)					! grid spacing [cm]
		CALL attr_real(grp, 'D', Diff)					! diffusivity [cm^2/ms]
		CALL attr_int (grp, 'nx', nx)
		CALL attr_int (grp, 'ny', ny)
		CALL attr_int (grp, 'nz', nz)
		CALL attr_int (grp, 'nv', nv)
		CALL attr_str (grp, 'units', 'time: ms, space: cm')
		CALL h5gclose_f(grp, err)

		! time series
		CALL create_series('x',    5, fdims, 'state (u,v,w) per frame, dims (nx,ny,nz,nv,frame)', dset_x)
		CALL create_series('dxdt', 5, fdims, 'time derivative of (u,v,w) per frame, dims (nx,ny,nz,nv,frame)', dset_dxdt)
		CALL create_series('t',    1, tdims, 'model time of each frame [ms]', dset_t)
	END SUBROUTINE h5_run_open

	SUBROUTINE h5_run_append(x, dxdt, t)
		REAL, INTENT(in)	:: x(nx,ny,nz,nv), dxdt(nx,ny,nz,nv), t
		INTEGER(HSIZE_T), PARAMETER :: fdims(4) = [INT(nx,HSIZE_T), INT(ny,HSIZE_T), INT(nz,HSIZE_T), INT(nv,HSIZE_T)]
		INTEGER(HSIZE_T), PARAMETER :: tdims(0) = [INTEGER(HSIZE_T) ::]
		REAL	:: tbuf(1)
		INTEGER	:: err
		tbuf(1) = t
		CALL append_frame(dset_x,    5, fdims, x,    'x')
		CALL append_frame(dset_dxdt, 5, fdims, dxdt, 'dxdt')
		CALL append_frame(dset_t,    1, tdims, tbuf, 't')
		nframes = nframes + 1
		CALL h5fflush_f(file_id, H5F_SCOPE_GLOBAL_F, err);			CALL check(err, 'flush')
	END SUBROUTINE h5_run_append

	SUBROUTINE h5_run_close()
		INTEGER	:: err
		CALL h5dclose_f(dset_x, err)
		CALL h5dclose_f(dset_dxdt, err)
		CALL h5dclose_f(dset_t, err)
		CALL h5fclose_f(file_id, err);								CALL check(err, 'close')
		CALL h5close_f(err)
	END SUBROUTINE h5_run_close

END MODULE fenkar_h5
