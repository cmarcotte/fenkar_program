# Sample the 3x3 neighbourhood of (u, v, w) and their time derivatives at every
# intersection of the u = U_LEVEL and du/dt = DU_LEVEL contours (spiral-core
# candidates, see `findCores`), for every frame of a simulation run.
#
#   julia -t auto --project=julia julia/scripts/sampling_turb_near_cores.jl run.h5 [out.h5] [frames]
#
# If no output file is given it defaults to data/<run>_sampling.h5; `frames` is
# a range a:b or a:s:b (default: all frames).
#
# Output (HDF5): /dat (see `COLUMNS`), /params (all run parameters, copied from
# the run file), /sampling (contour levels, source file, frame count).
using Printf, HDF5, FenkarAnalysis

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

# 3x3 stencil of field k around grid point (q, p), column-major order.
stencil(a, q, p, k) = ntuple(i -> a[q + mod(i - 1, 3) - 1, p + div(i - 1, 3) - 1, 1, k], 9)
samples(a, q, p) = LocalSamples{9, Float32}(stencil(a, q, p, 1), stencil(a, q, p, 2), stencil(a, q, p, 3))

# Sample all cores in one frame whose 3x3 stencil lies inside the grid.
function sampleFrame(x, dx, t, dh)
    nx, ny = size(x, 1), size(x, 2)
    pts = Point{9, Float32}[]
    for pt in findCores(view(x, :, :, 1, 1), view(dx, :, :, 1, 1))
        q = Int(round(pt[1]))
        p = Int(round(pt[2]))
        if 2 <= q <= nx - 1 && 2 <= p <= ny - 1
            stc = SpaceTimeCoords((pt[1] * dh, pt[2] * dh), t)
            push!(pts, Point{9, Float32}(stc, samples(x, q, p), samples(dx, q, p)))
        end
    end
    return pts
end

function (@main)(ARGS)
    length(ARGS) >= 1 || error("usage: sampling_turb_near_cores.jl <run.h5> [out.h5] [frames]")
    runPath = ARGS[1]
    outPath = get(ARGS, 2, outputPath(runPath, "sampling.h5"))

    openRun(runPath) do run
        frames = parseFrames(get(ARGS, 3, nothing), run)
        dh = gridSpacing(run)
        @printf("%s: %d frames, grid %s, dt_write = %g ms\n",
            runPath, length(frames), frameShape(run)[1:3], run.params["dt_write"])

        perFrame = mapFrames((x, dx, k) -> sampleFrame(x, dx, run.t[k], dh), run, frames)
        data = reduce(vcat, perFrame; init = Point{9, Float32}[])

        h5open(outPath, "w") do f
            writeTable(f, "dat", toMatrix(data); columns = COLUMNS)
            writeParams(f, run.params)
            writeParams(f; name = "sampling", source = abspath(run.path),
                u_level = U_LEVEL, du_level = DU_LEVEL,
                first_frame = first(frames), last_frame = last(frames), nframes = length(frames))
        end
        @printf("wrote %d samples to %s\n", length(data), outPath)
    end
    return nothing
end
