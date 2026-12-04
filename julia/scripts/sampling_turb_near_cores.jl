using Printf, DelimitedFiles, LinearAlgebra, Makie, LinearAlgebra
include(joinpath(@__DIR__, "..", "src", "common.jl"))

const dt::Float32 = 5.0 		# ms
const dh::Float32 = 0.02		# cm


# pair iterator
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

# bounding box Rectangle struct
mutable struct Rectangle{T <: AbstractFloat}
	left::T
	right::T
	bottom::T
	top::T
end

# compute the intersection of Rectangles
function rectIntersection(r1::Rectangle{T}, r2::Rectangle{T})::Bool where T <: AbstractFloat
	return (r1.left <= r2.right && r1.right >= r2.left && r1.top >= r2.bottom && r1.bottom <= r2.top ) 
end

function init!(r::Rectangle{T}) where T <: AbstractFloat
	r.left = T(+Inf)
	r.right = T(-Inf)
	r.bottom = T(+Inf)
	r.top = T(-Inf)
	return nothing
end

function adapt!(r::Rectangle{T}, vs::Vector{NTuple{2,T}}) where T <: AbstractFloat
	init!(r)
	for v in vs
		r.left 		= min(r.left, 	v[1])
		r.right 	= max(r.right, 	v[1])
		r.bottom 	= min(r.bottom, v[2])
		r.top 		= max(r.top, 		v[2])
	end
	return nothing
end

function computeIntersects!(intersects::Vector{NTuple{2,T}}, cs0, cs1) where T <: AbstractFloat
	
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
	for c0 in cs0.contours, c1 in cs1.contours 							# O(c^2)
		
		# iterate over isolated lines
		for l0 in c0.lines
			adapt!(r0, l0.vertices)			
			
			for l1 in c1.lines										# O(l^2)
				adapt!(r1, l1.vertices)
				
				# iterate over vertices on each line only if the bounding boxes for l0 and l1 intersect:
				if rectIntersection(r0, r1)							
					
					# compute intersections
					for (p00, p01) in PairIterator(l0.vertices)			# O(v^2)	
						
						r00.left 	= min(p00[1], p01[1])
						r00.right 	= max(p00[1], p01[1])
						r00.bottom 	= min(p00[2], p01[2])
						r00.top 	= max(p00[2], p01[2])
						
						
						for (q00, q01) in PairIterator(l1.vertices)		
																					
							r11.left 	= min(q00[1], q01[1])
							r11.right 	= max(q00[1], q01[1])
							r11.bottom 	= min(q00[2], q01[2])
							r11.top 	= max(q00[2], q01[2])
							
							
							if rectIntersection(r00,r11)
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

struct SpaceTimeCoords{T}
	space::NTuple{2,T}
	time::T
end

struct LocalSamples{D,T}
	u::NTuple{D,T}
	v::NTuple{D,T}
	w::NTuple{D,T}
end

struct Point{D,T}
	xyt::SpaceTimeCoords{T}
	StateSamples::LocalSamples{D,T}
	DerivSamples::LocalSamples{D,T}
end


function writeToText(data, file::String)
	out = Array{Float32, 2}(undef, length(data), 3 + 3*2*9)
	for (n, pt) in enumerate(data)
		out[n,   1] 		 = pt.xyt.time
		out[n, 2:3] 		.= pt.xyt.space
		out[n, 4:12]		.= pt.StateSamples.u
		out[n, 13:21]	.= pt.StateSamples.v
		out[n, 22:30]	.= pt.StateSamples.w
		out[n, 31:39]	.= pt.DerivSamples.u
		out[n, 40:48]	.= pt.DerivSamples.v
		out[n, 49:57]	.= pt.DerivSamples.w
	end
	open(file, "w") do io
		writedlm(io, out)
	end
	return out
end

function (@main)(ARGS)
	
	stateDir = OUT_DIR
	times = 1:999
	shape = (512,512,1,3)
	
	x = Array{Float32, 4}(undef, shape...);
	dx= Array{Float32, 4}(undef, shape...);
	
	# dataset
	data = Vector{Point{9, Float32}}(undef, 0)
	
	for t in times
		fname = @sprintf("%s/fenkar_%3d_%3d_%3d_%4d.dat",stateDir,shape[1],shape[2],shape[3],t)
		readFile!(x, dx, fname)
		
		# level sets
		cs0 = Makie.Contours.contours(1:shape[1], 1:shape[2],  x[:,:,1,1], [Float32(0.13)])
		cs1 = Makie.Contours.contours(1:shape[1], 1:shape[2], dx[:,:,1,1], [zero(Float32)])
		
		# accumulate intersections
		intersects = Vector{NTuple{2,Float32}}(undef, 0)
		computeIntersects!(intersects, cs0, cs1)
		
		for pt in intersects
			# form the spacetime points and samples per intersection
			q = Int(round(pt[1])); p = Int(round(pt[2]));
			if q-1 >= 1 && q+1 <= shape[1] && p-1 >= 1 && p+1 <= shape[2]
				STC = SpaceTimeCoords((pt[1]*dh, pt[2]*dh), t*dt)
				StateSamples = LocalSamples{9,Float32}(
					(x[q-1,p-1,1,1], x[q,p-1,1,1], x[q+1,p-1,1,1], x[q-1,p,1,1], x[q,p,1,1], x[q+1,p,1,1], x[q-1,p+1,1,1], x[q,p+1,1,1], x[q-1,p+1,1,1]),
					(x[q-1,p-1,1,2], x[q,p-1,1,2], x[q+1,p-1,1,2], x[q-1,p,1,2], x[q,p,1,2], x[q+1,p,1,2], x[q-1,p+1,1,2], x[q,p+1,1,2], x[q-1,p+1,1,2]),
					(x[q-1,p-1,1,3], x[q,p-1,1,3], x[q+1,p-1,1,3], x[q-1,p,1,3], x[q,p,1,3], x[q+1,p,1,3], x[q-1,p+1,1,3], x[q,p+1,1,3], x[q-1,p+1,1,3]),
				)
				DerivSamples = LocalSamples{9,Float32}(
					(dx[q-1,p-1,1,1], dx[q,p-1,1,1], dx[q+1,p-1,1,1], dx[q-1,p,1,1], dx[q,p,1,1], dx[q+1,p,1,1], dx[q-1,p+1,1,1], dx[q,p+1,1,1], dx[q-1,p+1,1,1]),
					(dx[q-1,p-1,1,2], dx[q,p-1,1,2], dx[q+1,p-1,1,2], dx[q-1,p,1,2], dx[q,p,1,2], dx[q+1,p,1,2], dx[q-1,p+1,1,2], dx[q,p+1,1,2], dx[q-1,p+1,1,2]),
					(dx[q-1,p-1,1,3], dx[q,p-1,1,3], dx[q+1,p-1,1,3], dx[q-1,p,1,3], dx[q,p,1,3], dx[q+1,p,1,3], dx[q-1,p+1,1,3], dx[q,p+1,1,3], dx[q-1,p+1,1,3]),
				)
				# form the Point struct
				p = Point{9, Float32}(
					STC, StateSamples, DerivSamples
				)
				# push it to the data
				push!(data, p)
			end
		end
	end
	
	writeToText(data, joinpath(DATA_DIR, "sampling_turb_near_cores.dat"))
	
	return nothing
	
end

