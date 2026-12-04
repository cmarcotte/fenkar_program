using Makie, LinearAlgebra, BenchmarkTools, GLMakie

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

function computeLevels(u::Array{T,3}) where T <: Number
	
	# compute the level sets
	cs0 = Makie.Contours.contours(1:size(u,1),1:size(u,2), u[:,:,1],[T(0.5)])
	cs1 = Makie.Contours.contours(1:size(u,1),1:size(u,2), u[:,:,2],[T(0.5)])
	
	return (cs0, cs1)
end

function main()
	
	# input field (random could be stress-test)
	u = zeros(Float32, 512, 512, 2)
	@inbounds for i in 1:size(u,1), j in 1:size(u,2)
		u[i,j,1] = exp(-sqrt(1/prod(size(u)))*((i-size(u,1)/2)^2 + (j-size(u,2)/2)^2))
		u[i,j,2] = 0.5*(1.0 + tanh(0.01*(i-size(u,1)/2)))
	end
	
	#
	fig = Figure()
	ax = Axis(fig[1,1], aspect=DataAspect())
	#
	# level sets
	cs0, cs1 = computeLevels(u)
	
	#
	for c0 in cs0.contours, l0 in c0.lines
		lines!(ax, l0.vertices, color=:black)
	end
	for c1 in cs1.contours, l1 in c1.lines
		lines!(ax, l1.vertices, color=:red)
	end
	#
	
	# accumulator
	intersects = Vector{NTuple{2,eltype(u)}}(undef,0)
	
	# accumulate intersections
	computeIntersects!(intersects, cs0, cs1)
	
	#
	scatter!(ax, intersects, color=:green)
	#
	@show intersects
	
	intersects = Vector{NTuple{2,eltype(u)}}(undef,0)
	@benchmark computeIntersects!($intersects, $cs0, $cs1)
	
	return nothing
end

main()

