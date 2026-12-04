using Printf, DelimitedFiles, Makie, HDF5
include(joinpath(@__DIR__, "..", "src", "common.jl"))

const dt::Float32 = 5.0  # ms
const dh::Float32 = 0.02 # cm

struct SpaceTimeCoords{T}
    space::NTuple{2, T}
    time::T
end

struct LocalSamples{D, T}
    u::NTuple{D, T}
    v::NTuple{D, T}
    w::NTuple{D, T}
end

struct Point{D, T}
    xyt::SpaceTimeCoords{T}
    StateSamples::LocalSamples{D, T}
    DerivSamples::LocalSamples{D, T}
end

# Columns: t, x, y, then 3x3 stencils (column-major over (dx,dy) offsets) of
# u, v, w (cols 4:30) and du, dv, dw (cols 31:57).
function toMatrix(data)
    out = Array{Float32, 2}(undef, length(data), 3 + 3 * 2 * 9)
    for (n, pt) in enumerate(data)
        out[n, 1] = pt.xyt.time
        out[n, 2:3] .= pt.xyt.space
        out[n, 4:12] .= pt.StateSamples.u
        out[n, 13:21] .= pt.StateSamples.v
        out[n, 22:30] .= pt.StateSamples.w
        out[n, 31:39] .= pt.DerivSamples.u
        out[n, 40:48] .= pt.DerivSamples.v
        out[n, 49:57] .= pt.DerivSamples.w
    end
    return out
end

function writeToText(out::AbstractMatrix, file::String)
    open(file, "w") do io
        writedlm(io, out)
    end
    return out
end

function writeToHDF5(out::AbstractMatrix, file::String)
    h5open(file, "w") do f
        f["dat"] = out
        HDF5.attributes(f[
            "dat",
        ])[
            "columns",
        ] = "t, x, y, u[3x3], v[3x3], w[3x3], du[3x3], dv[3x3], dw[3x3]; stencils ordered (q-1,p-1),(q,p-1),(q+1,p-1),(q-1,p),...,(q+1,p+1)"
    end
    return out
end

# 3x3 stencil of field k around grid point (q, p), column-major order.
stencil(a, q, p, k) = ntuple(i -> a[q + mod(i - 1, 3) - 1, p + div(i - 1, 3) - 1, 1, k], 9)

# Sample all contour intersections in one frame.
function sampleFrame!(pts, x, dx, t, shape)
    empty!(pts)
    u = @view x[:, :, 1, 1]
    du = @view dx[:, :, 1, 1]
    # level sets
    cs0 = Makie.Contours.contours(1:shape[1], 1:shape[2], u, [Float32(0.13)])
    cs1 = Makie.Contours.contours(1:shape[1], 1:shape[2], du, [zero(Float32)])
    intersects = sort!(contourIntersections!(NTuple{2, Float32}[], cs0, cs1))
    for pt in intersects
        # form the spacetime points and samples per intersection
        q = Int(round(pt[1]))
        p = Int(round(pt[2]))
        if q - 1 >= 1 && q + 1 <= shape[1] && p - 1 >= 1 && p + 1 <= shape[2]
            STC = SpaceTimeCoords((pt[1] * dh, pt[2] * dh), t * dt)
            StateSamples = LocalSamples{9, Float32}(
                stencil(x, q, p, 1),
                stencil(x, q, p, 2),
                stencil(x, q, p, 3),
            )
            DerivSamples = LocalSamples{9, Float32}(
                stencil(dx, q, p, 1),
                stencil(dx, q, p, 2),
                stencil(dx, q, p, 3),
            )
            push!(pts, Point{9, Float32}(STC, StateSamples, DerivSamples))
        end
    end
    return pts
end

function (@main)(ARGS)

    stateDir = OUT_DIR
    times = 1:7992
    shape = (512, 512, 1, 3)

    # frames are independent: process them in parallel (julia -t auto),
    # one read buffer per task, results stored per frame to keep time order
    perFrame = Vector{Vector{Point{9, Float32}}}(undef, length(times))
    chunks = Iterators.partition(eachindex(times), cld(length(times), Threads.nthreads()))
    tasks = map(chunks) do idx
        Threads.@spawn begin
            x = Array{Float32, 4}(undef, shape...)
            dx = Array{Float32, 4}(undef, shape...)
            for i in idx
                t = times[i]
                fname = @sprintf(
                    "%s/fenkar_%3d_%3d_%3d_%4d.dat",
                    stateDir,
                    shape[1],
                    shape[2],
                    shape[3],
                    t,
                )
                readFile!(x, dx, fname)
                perFrame[i] = sampleFrame!(Point{9, Float32}[], x, dx, t, shape)
            end
        end
    end
    foreach(wait, tasks)
    data = reduce(vcat, perFrame)

    out = toMatrix(data)
    writeToHDF5(out, joinpath(DATA_DIR, "sampling_turb_near_cores_5.h5"))
    writeToText(out, joinpath(DATA_DIR, "sampling_turb_near_cores_5.dat"))

    return nothing

end
