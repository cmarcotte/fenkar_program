# Sample the 3x3 neighbourhood of (u, v, w) and their time derivatives at every
# intersection of the u = U_LEVEL and du/dt = 0 contours (spiral-core candidates),
# for every frame of a simulation run.
#
#   julia -t auto --project=julia julia/scripts/sampling_turb_near_cores.jl [run.h5] [out.h5]
#
# Output (HDF5): /dat (see `COLUMNS`), /params (all run parameters, copied from
# the run file), /sampling (contour levels, source file, frame count).
using Printf, Makie, HDF5
include(joinpath(@__DIR__, "..", "src", "common.jl"))

const U_LEVEL = 0.13f0       # u contour level
const DU_LEVEL = 0.0f0       # du/dt contour level
const COLUMNS = "t, x, y, u[3x3], v[3x3], w[3x3], du[3x3], dv[3x3], dw[3x3]; t in ms, x/y in cm; " *
    "stencils ordered (q-1,p-1),(q,p-1),(q+1,p-1),(q-1,p),...,(q+1,p+1)"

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

function writeToHDF5(out::AbstractMatrix, file::String, run::FenkarRun, frames)
    h5open(file, "w") do f
        f["dat"] = out
        HDF5.attributes(f["dat"])["columns"] = COLUMNS
        writeParams(f, run.params)
        writeParams(
            f, Dict{String, Any}();
            name = "sampling",
            source = abspath(run.path),
            u_level = U_LEVEL,
            du_level = DU_LEVEL,
            first_frame = first(frames),
            last_frame = last(frames),
            nframes = length(frames),
        )
    end
    return out
end

# 3x3 stencil of field k around grid point (q, p), column-major order.
stencil(a, q, p, k) = ntuple(i -> a[q + mod(i - 1, 3) - 1, p + div(i - 1, 3) - 1, 1, k], 9)

# Sample all contour intersections in one frame.
function sampleFrame!(pts, x, dx, t, shape, dh)
    empty!(pts)
    u = @view x[:, :, 1, 1]
    du = @view dx[:, :, 1, 1]
    # level sets
    cs0 = Makie.Contours.contours(1:shape[1], 1:shape[2], u, [U_LEVEL])
    cs1 = Makie.Contours.contours(1:shape[1], 1:shape[2], du, [DU_LEVEL])
    intersects = sort!(contourIntersections!(NTuple{2, Float32}[], cs0, cs1))
    for pt in intersects
        # form the spacetime points and samples per intersection
        q = Int(round(pt[1]))
        p = Int(round(pt[2]))
        if q - 1 >= 1 && q + 1 <= shape[1] && p - 1 >= 1 && p + 1 <= shape[2]
            STC = SpaceTimeCoords((pt[1] * dh, pt[2] * dh), t)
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

    runPath = length(ARGS) >= 1 ? ARGS[1] : runFile(512, 512, 1)
    outPath = length(ARGS) >= 2 ? ARGS[2] : joinpath(DATA_DIR, "sampling_turb_near_cores_5.h5")

    openRun(runPath) do run
        shape = frameShape(run)
        dh = Float32(run.params["dx"])   # grid spacing [cm], from the run
        frames = 1:nframes(run)
        @printf("%s: %d frames, grid %s, dt_write = %g ms\n", runPath, length(frames), shape[1:3], run.params["dt_write"])

        # frames are independent: process them in parallel (julia -t auto),
        # one read buffer per task, results stored per frame to keep time order
        perFrame = Vector{Vector{Point{9, Float32}}}(undef, length(frames))
        chunks = Iterators.partition(eachindex(frames), cld(length(frames), Threads.nthreads()))
        tasks = map(chunks) do idx
            Threads.@spawn begin
                x = Array{Float32, 4}(undef, shape...)
                dx = Array{Float32, 4}(undef, shape...)
                for i in idx
                    k = frames[i]
                    readFrame!(x, dx, run, k)
                    perFrame[i] = sampleFrame!(Point{9, Float32}[], x, dx, run.t[k], shape, dh)
                end
            end
        end
        foreach(wait, tasks)
        data = reduce(vcat, perFrame)

        writeToHDF5(toMatrix(data), outPath, run, frames)
        @printf("wrote %d samples to %s\n", length(data), outPath)
    end

    return nothing

end
