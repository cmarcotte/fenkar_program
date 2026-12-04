using Printf, ProgressBars, DelimitedFiles, GLMakie, LinearAlgebra, HDF5
include(joinpath(@__DIR__, "..", "src", "common.jl"))

function main()

	shape = (512,512,1,3)
	run = openRun(runFile(shape[1], shape[2], shape[3]))
	times = 1:nframes(run)
	dh = Float32(run.params["dx"])		# grid spacing [cm]
	
	x = rand(Float32,shape...);
	dx= similar(x);
	
	nsamples = Int(round(1e-3 * prod(shape)))
	
	pos = Matrix{Float32}(undef, length(times)*nsamples, 3)
	fea = Matrix{Float32}(undef, length(times)*nsamples, 6)
	
	for t in ProgressBar(times)
		
		readFrame!(x, dx, run, t)
		
		for n in 1:nsamples
			positions = (t,(rand(1:shape[n]) for n in 1:2)...)
			features = (
									(x[positions[2:end]...,1,n] for n in 1:3)...,
								 	(dx[positions[2:end]...,1,n] for n in 1:3)...
								 )
			pos[nsamples*(t-1)+n,:] .= (run.t[t], dh*positions[2], dh*positions[3])
			fea[nsamples*(t-1)+n,:] .= features
		end
		
	end
		
	h5open("/media/data/core datasets/turbulent_rand_samp_extended.h5", "w") do f
		f["pos"] = pos		# (t [ms], x [cm], y [cm])
		f["fea"] = fea		# (u, v, w, du, dv, dw)
		writeParams(f, run.params; source = abspath(run.path))
	end
	close(run)
	
	return nothing
end

main()

