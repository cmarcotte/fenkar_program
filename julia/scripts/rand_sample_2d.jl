using Printf, ProgressBars, DelimitedFiles, GLMakie, LinearAlgebra, HDF5
include(joinpath(@__DIR__, "..", "src", "common.jl"))

const dt = 5.0 		# ms
const dh = 0.02		# cm

function main()

	stateDir = OUT_DIR
	times = 1:4000
	shape = (512,512,1,3)
	
	x = rand(Float32,shape...);
	dx= similar(x);
	
	nsamples = Int(round(1e-3 * prod(shape)))
	
	pos = Matrix{Float32}(undef, length(times)*nsamples, 3)
	fea = Matrix{Float32}(undef, length(times)*nsamples, 6)
	
	for t in ProgressBar(times)
		
		fname = @sprintf("%s/fenkar_%3d_%3d_%3d_%4d.dat",stateDir,shape[1],shape[2],shape[3],t)
		readFile!(x, dx, fname)
		
		for n in 1:nsamples
			positions = (t,(rand(1:shape[n]) for n in 1:2)...)
			features = (
									(x[positions[2:end]...,1,n] for n in 1:3)...,
								 	(dx[positions[2:end]...,1,n] for n in 1:3)...
								 )
			pos[nsamples*(t-1)+n,:] .= ((dt, dh, dh) .* positions)
			fea[nsamples*(t-1)+n,:] .= features
		end
		
	end
		
	save("/media/data/core datasets/turbulent_rand_samp_extended.h5", Dict("pos"=>pos, "fea"=>fea))
	
	return nothing
end

main()

