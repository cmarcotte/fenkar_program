using Printf, ProgressBars, DelimitedFiles, GLMakie, LinearAlgebra, HDF5
include(joinpath(@__DIR__, "..", "src", "common.jl"))

const dt = 5.0 		# ms
const uth = 0.5	# ucsi

function volumeMakie(times; shape = (200, 200, 1, 3), dt = dt)
	
	x = rand(Float32,shape...);
	
	U = Observable(x[:,:,:,1])
	V = Observable(x[:,:,:,2])
	W = Observable(x[:,:,:,3])

	fig = Figure(size = (1600, 600))
	axs = [Axis3(fig[1,i], aspect=:data, elevation=0.75, azimuth=2.65, perspectiveness=0.2) for i in 1:3]
	volume!(axs[1],U,algorithm=:mip,colormap="Oranges",transparency=true,rasterize=true)
	volume!(axs[2],V,algorithm=:mip,colormap="Purples",transparency=true,rasterize=true)
	volume!(axs[3],W,algorithm=:mip,colormap="Greens",transparency=true,rasterize=true)
	for ax in axs
		hidedecorations!(ax)
	end
	Colorbar(fig[2,1]; vertical = false, flipaxis = false, colorrange=(0,1), colormap="Oranges", label=L"$u$")
	Colorbar(fig[2,2]; vertical = false, flipaxis = false, colorrange=(0,1), colormap="Purples", label=L"$v$")
	Colorbar(fig[2,3]; vertical = false, flipaxis = false, colorrange=(0,1), colormap="Greens",  label=L"$w$")
	tit = Label(fig[0, :], text = L"$t = 0$ [ms]", fontsize = 32)
	resize_to_layout!(fig)

	record(fig, joinpath(DATA_DIR, "volumeMakie.mp4"), ProgressBar(times); framerate=30) do t
		try
			fname = @sprintf("%s/fenkar_%3d_%3d_%3d_%4d.dat",OUT_DIR,shape[1],shape[2],shape[3],t)
			#print("Reading from $(fname):\n")
			readFile!(x, fname)
			tit.text[] = L"$t = %$(dt*(t-first(times)))$ [ms]"
			U[] = x[:,:,:,1]
			V[] = x[:,:,:,2]
			W[] = x[:,:,:,3]
		catch
		end
	end
	
	return nothing
end

function heatmapsMakie(times; shape = (200, 200, 1, 3), dt = dt)

	x = rand(Float32,shape...);
	
	Zs = unique(collect(range(1, stop=shape[3]; step=5)))
	us = [Observable(x[:,:,z,1]) for z in Zs]
	vs = [Observable(x[:,:,z,2]) for z in Zs]
	ws = [Observable(x[:,:,z,3]) for z in Zs]

	fig = Figure(size = (250*length(Zs), 750))
	axs = [ Axis(fig[i, j], width = shape[1], height = shape[2], title=(i==1 ? L"$z=%$(Zs[j]*0.02)$ [cm]" : "")) for i in 1:3, j in 1:length(Zs) ]

	for ax in axs
		hidedecorations!(ax)
	end
	
	for j in 1:length(Zs)
		heatmap!(axs[1,j],us[j],colormap="Oranges",colorrange=(0,1),rasterize=true)
		heatmap!(axs[2,j],vs[j],colormap="Purples",colorrange=(0,1),rasterize=true)
		heatmap!(axs[3,j],ws[j],colormap="Greens", colorrange=(0,1),rasterize=true)
		for i in 1:3
		contour!(axs[i,j],us[j],levels=[0.5])
		contour!(axs[i,j],vs[j],levels=[0.5])
		contour!(axs[i,j],ws[j],levels=[0.5])
		end
		#axs[1,j].title = "$(round(Zs[j]*0.02; digits=3)) [cm]"
	end
	Colorbar(fig[1,length(Zs)+1]; colorrange=(0,1), colormap="Oranges", label=L"u")
	Colorbar(fig[2,length(Zs)+1]; colorrange=(0,1), colormap="Purples", label=L"v")
	Colorbar(fig[3,length(Zs)+1]; colorrange=(0,1), colormap="Greens",  label=L"w")
	tit = Label(fig[0,:], text = L"$t = 0$ [ms]", fontsize = 32)
	resize_to_layout!(fig)

	traces = []
	traceInds = CartesianIndex(Tuple(rand(1:shape[i]) for i in 1:length(shape)-1))
	record(fig, joinpath(DATA_DIR, "heatmapsMakie.mp4"), ProgressBar(times); framerate=30) do t
		fname = @sprintf("%s/fenkar_%3d_%3d_%3d_%4d.dat",OUT_DIR,shape[1],shape[2],shape[3],t)
		#print("Reading from $(fname):\n")
		readFile!(x, fname)
		tit.text[] = L"$t = %$(dt*(t-first(times)))$ [ms]"
		for (j,z) in enumerate(Zs)
			us[j][] = x[:,:,z,1]
			vs[j][] = x[:,:,z,2]
			ws[j][] = x[:,:,z,3]
		end
		push!(traces, x[traceInds,:])
	end
	
	traces = reduce(hcat,traces)
	
	return transpose(traces)
end

function voltageMakie(times; shape = (200, 200, 1, 3), dt = dt)

	x = rand(Float32,shape...);
	dx= similar(x);
	
	Zs = unique(collect(range(1, stop=shape[3]; step=5)))
	us = [Observable(x[:,:,z,1]) for z in Zs]
	vs = [Observable(x[:,:,z,2]) for z in Zs]
	ws = [Observable(x[:,:,z,3]) for z in Zs]
	dus = [Observable(dx[:,:,z,1]) for z in Zs]
	dvs = [Observable(dx[:,:,z,2]) for z in Zs]
	dws = [Observable(dx[:,:,z,3]) for z in Zs]
	
	fig = Figure(size = (750,750))
	axs = [ Axis(fig[i, j], width = shape[1], height = shape[2]) for i in 1:1, j in 1:length(Zs) ]

	for ax in axs
		hidedecorations!(ax)
	end
	
	for j in 1:length(Zs)
		heatmap!(axs[1,j],us[j],colormap="Oranges",colorrange=(0,1),rasterize=true)
		for i in 1:1
			contour!(axs[i,j],us[j],levels=[0.5], color="black")
			contour!(axs[i,j],dus[j],levels=[0.0], color="white")
		end
	end
	Colorbar(fig[1,length(Zs)+1]; colorrange=(0,1), colormap="Oranges", label=L"u")
	tit = Label(fig[0,:], text = L"$t = 0$ [ms]", fontsize = 32)
	resize_to_layout!(fig)

	record(fig, joinpath(DATA_DIR, "voltageMakie.mp4"), ProgressBar(times); framerate=30) do t
		fname = @sprintf("%s/fenkar_%3d_%3d_%3d_%4d.dat",OUT_DIR,shape[1],shape[2],shape[3],t)
		#print("Reading from $(fname):\n")
		readFile!(x, dx, fname)
		tit.text[] = L"$t = %$(dt*(t-first(times)))$ [ms]"
		for (j,z) in enumerate(Zs)
			us[j][] = x[:,:,z,1]
			dus[j][] = dx[:,:,z,1]
		end
	end
	return nothing
end

function tracesMakie(times, traces; shape = (200, 200, 1, 3), dt = dt)

	var = ["u","v","w"]
	fig = Figure(size = (1200,400))
	ax = Axis(fig[1,1], width=1100, height=300; xlabel=L"$ t $ [ms]")
	for n in 1:3
		lines!(ax, dt.*(times.-first(times)), traces[:,n], label=L"%$(var[n])")
	end
	fig[0,1] = Legend(fig, ax, "", framevisible = false, nbanks=3)
	resize_to_layout!(fig)
	save(joinpath(DATA_DIR, "tracesMakie.png"), fig)
	
	return nothing
end

struct PairIterator{T}
    it::Vector{T}
end

# Required method
function Base.iterate(p::PairIterator, i::Int=1)
    l = length(p.it)
    if i >= l
        return nothing
    else
        j = i+1
        return (p.it[i], p.it[j]), i+1
    end
end

# Important optional methods
Base.eltype(::Type{PairIterator{T}}) where {T} = Tuple{T,T}
Base.length(p::PairIterator) = length(p.it)-1


function compute_cores(x, dx, t; uth = uth, dt = dt)
	
	u = view( x,:,:,1,1)
	v = view( x,:,:,1,2)
	w = view( x,:,:,1,3)
	du= view(dx,:,:,1,1)
	dv= view(dx,:,:,1,2)
	dw= view(dx,:,:,1,3)
	
	# compute the level set intersections...
	#=
		solve:
				0 == du(x,y)
				0 == u(x,y) - uth
	=#
	cs0 = Makie.Contours.contours(1:size(x,1),1:size(x,2),du,[0.0])
	cs1 = Makie.Contours.contours(1:size(x,1),1:size(x,2), u,[uth])
	
	intersects = Vector{NTuple{2,Float32}}(undef,0)
	iterateVertices!(intersects, cs0, cs1, t*dt)
	
	return intersects
end

function append_cores!(cores::Vector{NTuple{4,Float32}}, u, du, t; uth=0.5)
	  
  cs0 = Makie.Contours.contours(1:size(u,1),1:size(u,2),du,[0.0])
	cs1 = Makie.Contours.contours(1:size(u,1),1:size(u,2), u,[uth])
  
  iterateVertices!(cores, cs0, cs1, t)
  return nothing
end
  
function estimateChirality(z::NTuple{2,T}, u, du, t; li=0.05) where T <: AbstractFloat
	
	#=
	Solve optimization problem for
		min_(x,y,c) W(X-x,Y-y) |du(X,Y) - c * ((X,Y)-(x,y)) \times grad(u)(X,Y)|
	=#
	W(q) = exp(-(q[1]^2 + q[2]^2)*(li)^2);
	
	f(q) = sum(W(q) .* 1)
	
	return (z[1],z[2],T(c),T(t))
end

# bounding box Rectangle struct
mutable struct Rectangle{T <: Real}
	left::T
	right::T
	bottom::T
	top::T
end

# compute the intersection of Rectangles
function rectIntersection(r1::Rectangle{T}, r2::Rectangle{T})::Bool where T <: Real
	return (r1.left <= r2.right && r1.right >= r2.left && r1.top >= r2.bottom && r1.bottom <= r2.top ) 
end


function init!(r::Rectangle{T}) where T <: Real
	r.left = T(+Inf)
	r.right = T(-Inf)
	r.bottom = T(+Inf)
	r.top = T(-Inf)
	return nothing
end

function adapt!(r::Rectangle{T}, vs::Vector{NTuple{2,T}}) where T <: Real
	init!(r)
	for v in vs
		r.left 		= min(r.left, 	v[1])
		r.right 	= max(r.right, 	v[1])
		r.bottom 	= min(r.bottom, v[2])
		r.top 		= max(r.top, 		v[2])
	end
	return nothing
end


function computeIntersects!(intersects::Vector{NTuple{2,T}}, cs0, cs1) where T <: Number
	
	A = zeros(T,4,4)
	A[[1,2],3] .= T(-1.0)
	A[[3,4],4] .= T(-1.0)
	B = zeros(T,4)
	X = zeros(T,4)
	
	r0 = Rectangle(T(0.0), T(1.0), T(0.0), T(1.0))
	r1 = Rectangle(T(0.0), T(1.0), T(0.0), T(1.0))
	
	r00 = Rectangle(T(0.0), T(1.0), T(0.0), T(1.0))
	r11 = Rectangle(T(0.0), T(1.0), T(0.0), T(1.0))
		
	# iterate over levels
	for c0 in cs0.contours, c1 in cs1.contours 		# O(c^2)
		
		# iterate over isolated lines
		for l0 in c0.lines
			adapt!(r0, l0.vertices)			
			
			for l1 in c1.lines												# O(l^2)
				adapt!(r1, l1.vertices)
				
				# iterate over vertices on each line only if the bounding boxes for l0 and l1 intersect:
				if rectIntersection(r0, r1)							# O(v^2)
					
					# compute intersections
					for (p00, p01) in PairIterator(l0.vertices)				
						
						r00.left 		= min(p00[1], p01[1])
						r00.right 	= max(p00[1], p01[1])
						r00.bottom 	= min(p00[2], p01[2])
						r00.top 		= max(p00[2], p01[2])
						
						
						for (q00, q01) in PairIterator(l1.vertices)
																					
							r11.left 		= min(q00[1], q01[1])
							r11.right 	= max(q00[1], q01[1])
							r11.bottom 	= min(q00[2], q01[2])
							r11.top 		= max(q00[2], q01[2])
							
							
							if rectIntersection(r00,r11)
								#print("\t $(r00)\n")
								#print("\t\t $(r11)\n")
								
								A[1,1] = (p01[1]-p00[1])
								A[2,2] = (q01[1]-q00[1])
								A[3,1] = (p01[2]-p00[2])
								A[4,2] = (q01[2]-q00[2])
								B[1] = -p00[1]							
								B[2] = -q00[1]
								B[3] = -p00[2]
								B[4] = -q00[2]
								
								try
									X .= A\B
									if 0 <= X[1] && X[1] < 1.0 && 0 <= X[2] && X[2] < 1
										push!(intersects, (X[3], X[4]))
									end
								catch
									@warn "Parallel segments!"
									X .= T(NaN)
								end
							end
						end
					end
				end
			end
		end
	end
	return nothing
end

function computeIntersects!(intersects::Vector{NTuple{3,T}}, cs0, cs1, t::T) where T <: Number
	
	A = zeros(T,4,4)
	A[[1,2],3] .= T(-1.0)
	A[[3,4],4] .= T(-1.0)
	B = zeros(T,4)
	X = zeros(T,4)
	
	r0 = Rectangle(T(0.0), T(1.0), T(0.0), T(1.0))
	r1 = Rectangle(T(0.0), T(1.0), T(0.0), T(1.0))
	
	r00 = Rectangle(T(0.0), T(1.0), T(0.0), T(1.0))
	r11 = Rectangle(T(0.0), T(1.0), T(0.0), T(1.0))
		
	# iterate over levels
	for c0 in cs0.contours, c1 in cs1.contours 		# O(c^2)
		
		# iterate over isolated lines
		for l0 in c0.lines
			adapt!(r0, l0.vertices)			
			
			for l1 in c1.lines												# O(l^2)
				adapt!(r1, l1.vertices)
				
				# iterate over vertices on each line only if the bounding boxes for l0 and l1 intersect:
				if rectIntersection(r0, r1)							# O(v^2)
					
					# compute intersections
					for (p00, p01) in PairIterator(l0.vertices)				
						
						r00.left 		= min(p00[1], p01[1])
						r00.right 	= max(p00[1], p01[1])
						r00.bottom 	= min(p00[2], p01[2])
						r00.top 		= max(p00[2], p01[2])
						
						
						for (q00, q01) in PairIterator(l1.vertices)
																					
							r11.left 		= min(q00[1], q01[1])
							r11.right 	= max(q00[1], q01[1])
							r11.bottom 	= min(q00[2], q01[2])
							r11.top 		= max(q00[2], q01[2])
							
							
							if rectIntersection(r00,r11)
								#print("\t $(r00)\n")
								#print("\t\t $(r11)\n")
								
								A[1,1] = (p01[1]-p00[1])
								A[2,2] = (q01[1]-q00[1])
								A[3,1] = (p01[2]-p00[2])
								A[4,2] = (q01[2]-q00[2])
								B[1] = -p00[1]							
								B[2] = -q00[1]
								B[3] = -p00[2]
								B[4] = -q00[2]
								
								try
									X .= A\B
									if 0 <= X[1] && X[1] < 1.0 && 0 <= X[2] && X[2] < 1
										push!(intersects, (X[3], X[4], t))
									end
								catch
									@warn "Parallel segments!"
									X .= T(NaN)
								end
							end
						end
					end
				end
			end
		end
	end
	return nothing
end

function computeLevels(u, uth::T) where T <: Number
	
	# compute the level sets
	cs = Makie.Contours.contours(1:size(u,1),1:size(u,2), u[:,:],[T(uth)])
	
	return cs
end

function debugPlot(u, du; uth=0.5f0)
		
	cs0 = computeLevels(du, 0.0f0)
	cs1 = computeLevels(u, uth)

	fig = Figure()
	ax = Axis(fig[1,1], aspect = DataAspect())
	
	heatmap!(ax, u)
	
	# iterate over levels
	for c0 in cs0.contours, c1 in cs1.contours 		# O(c^2)
		# iterate over isolated lines
		for l0 in c0.lines
			lines!(ax, l0.vertices, color=:black)
			
		# iterate over vertices on each line
			r0 = Rectangle(	mapreduce(p->p[1], min, l0.vertices), mapreduce(p->p[1], max, l0.vertices),
											mapreduce(p->p[2], min, l0.vertices), mapreduce(p->p[2], max, l0.vertices))
			print("\t r0: $(r0)\n")						
			lines!(ax, [(r0.left,r0.bottom),(r0.right, r0.bottom),(r0.right,r0.top),(r0.left,r0.top),(r0.left,r0.bottom)], color=:black, linestyle=:dash)
			for l1 in c1.lines					# O(l^2)
				lines!(ax, l1.vertices, color=:red)
				r1 = Rectangle(	mapreduce(p->p[1], min, l1.vertices), mapreduce(p->p[1], max, l1.vertices),
												mapreduce(p->p[2], min, l1.vertices), mapreduce(p->p[2], max, l1.vertices))
				lines!(ax, [(r1.left,r1.bottom),(r1.right, r1.bottom),(r1.right,r1.top),(r1.left,r1.top),(r1.left,r1.bottom)], color=:red, linestyle=:dash)
				print("\t\t r1: $(r1). Intersects? -> $(rectIntersection(r0,r1)).\n")
			end
		end
	end
	save(joinpath(DATA_DIR, "test.png"), fig, px_per_unit = 4)
end

function find_cores(times; shape = (200, 200, 1, 3), uth = uth, dt = dt)
	
	cores = Vector{NTuple{3,Float32}}(undef,0)
	
	x = rand(Float32,shape...);
	dx= similar(x);
	
	u = view( x,:,:,1,1)
  du= view(dx,:,:,1,1)
	
	for t in ProgressBar(times)
		
		fname = @sprintf("%s/fenkar_%3d_%3d_%3d_%4d.dat",OUT_DIR,shape[1],shape[2],shape[3],t)
		readFile!(x, dx, fname)
		
		cs0 = computeLevels(du, 0.0f0)
		cs1 = computeLevels(u, Float32(uth))
		
		computeIntersects!(cores, cs0, cs1, Float32(t*dt));
	end
	return cores
end
	
function main()

	times = 1:4000
	
	shape = parse.(Int, ARGS[1:end]); push!(shape, 3)
	
	#volumeMakie(times; shape = shape)
	#traces = heatmapsMakie(times; shape = shape)
	#tracesMakie(times, traces; shape = shape)
	
	cores = find_cores(times; shape = shape)
	
	save("/media/data/core datasets/turbulent_cores2.h5", Dict("dat"=>cores))
	
	return nothing
end

main()

