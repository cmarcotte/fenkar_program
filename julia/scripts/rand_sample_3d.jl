using Printf, ProgressBars, DelimitedFiles, FileIO, HDF5, FortranFiles

const dt = 2.0 		# ms
const dx = 0.015	# cm

const nx,ny,nz,nnz = 50,200,200,50
const u_tmp = zeros(Float64, (nnz+2), (ny+2), (nx+2));
const v_tmp = zeros(Float64, (nnz+1), (ny+1), (nx+1));
const w_tmp = zeros(Float64, (nnz+1), (ny+1), (nx+1));

function readRestarts(fnames; nproc=4)
	# this one just allocates, calls the in-place, and returns
	u = zeros(Float64,nx,ny,nz)
	v = zeros(Float64,nx,ny,nz)
	w = zeros(Float64,nx,ny,nz)
	
	readRestarts!(u, v, w, fnames; nproc=nproc)
	
	return (u,v,w)
end

function readRestarts!(u, v, w, fnames; nproc=4)
	# Check if the files and MPI processes match up first
	@assert length(fnames) == nproc
	# Check if the arrays are the correct size
	@assert size(u) == (nx,ny,nz)
	@assert size(v) == (nx,ny,nz)
	@assert size(w) == (nx,ny,nz)
	
	for (p,fname) in enumerate(fnames)
		open(fname,"r") do io
			gb = read(io, Float32)
			read!(io, u_tmp)
			read!(io, v_tmp)
			read!(io, w_tmp)
			u[1:nx,1:ny,1+(p-1)*nnz:(p+0)*nnz] .= u_tmp[begin+1:end-1,begin+1:end-1,begin+1:end-1]
			v[1:nx,1:ny,1+(p-1)*nnz:(p+0)*nnz] .= v_tmp[begin+1:end-0,begin+1:end-0,begin+1:end-0]
			w[1:nx,1:ny,1+(p-1)*nnz:(p+0)*nnz] .= w_tmp[begin+1:end-0,begin+1:end-0,begin+1:end-0]
		end
	end
	return nothing
end

function main()
	
	
	stateDir = "/media/data/testrun/state2"
	times = 1:1000
		
	fnames = [@sprintf("%s/%04d/restart3d.%03d",stateDir,first(times),p) for p in 0:3]
	u,v,w = readRestarts(fnames);
	
	shape = size(u)
	
	nsamples = Int(round(1e-3 * prod(shape)))
	
	pos = Matrix{Float64}(undef, length(times)*nsamples, 4)
	fea = Matrix{Float64}(undef, length(times)*nsamples, 3)
	
	for t in ProgressBar(times)
		
		fnames = [@sprintf("%s/%04d/restart3d.%03d",stateDir,t,p) for p in 0:3]
		readRestarts!(u, v, w, fnames; nproc=4)
		
		for n in 1:nsamples
			positions = (t,(rand(1:shape[n]) for n in 1:length(shape))...)
			features = (u[positions[2:end]...], v[positions[2:end]...], w[positions[2:end]...])
			pos[nsamples*(t-1)+n,:] .= ((dt, dx, dx, dx) .* positions)
			fea[nsamples*(t-1)+n,:] .= features
		end
		
	end
	
	save("/media/data/core datasets/3d_state_rand_samp_data.h5", Dict("pos"=>pos, "fea"=>fea))
	
	return nothing
end
main()
