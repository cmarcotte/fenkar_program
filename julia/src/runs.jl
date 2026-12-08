# ---------------------------------------------------------------------------
# Simulation runs (HDF5, one file per run, written by fortran/src/fenkar_h5.f90)
#
#   /x, /dxdt   Float32 (nx, ny, nz, nv, nframes)
#   /t          Float32 (nframes), model time of each frame [ms]
#   /params     attributes: model parameters (tsi ... ucsi, p) and numerics
#               (dt, dt_write, write_every, TT, t0, dx, D, nx, ny, nz, nv)
# ---------------------------------------------------------------------------

# Top-level data directory (simulation output lives in data/out, written by
# `make -C fortran run`). Figures/movies/derived datasets are written to data/.
const DATA_DIR = normpath(joinpath(@__DIR__, "..", "..", "data"))
const OUT_DIR = joinpath(DATA_DIR, "out")

"Default path of the run file for a given grid size."
runFile(nx, ny, nz) = joinpath(OUT_DIR, "fenkar_$(nx)_$(ny)_$(nz).h5")

"Derived output path `dir/<basename of runPath>_<suffix>`, e.g. `data/fenkar_512_512_1_cores.h5`."
outputPath(runPath::AbstractString, suffix::AbstractString; dir = DATA_DIR) =
    joinpath(dir, splitext(basename(runPath))[1] * "_" * suffix)

struct FenkarRun
    path::String
    file::HDF5.File
    x::HDF5.Dataset
    dxdt::HDF5.Dataset
    t::Vector{Float32}              # model time of each frame [ms]
    params::Dict{String, Any}       # all attributes of /params
end

"Read all attributes of an HDF5 object into a Dict."
readAttributes(obj) = Dict{String, Any}(k => read_attribute(obj, k) for k in keys(HDF5.attributes(obj)))

"""
    openRun(path = runFile(512, 512, 1))
    openRun(f, path)

Open a run file read-only. The second form calls `f(run)` and closes the file afterwards.
"""
function openRun(path::AbstractString = runFile(512, 512, 1))
    f = h5open(path, "r")
    return FenkarRun(path, f, f["x"], f["dxdt"], read(f["t"]), readAttributes(f["params"]))
end
openRun(f::Function, args...) = (r = openRun(args...); try f(r) finally close(r) end)
Base.close(r::FenkarRun) = close(r.file)

nframes(r::FenkarRun) = length(r.t)
frameShape(r::FenkarRun) = size(r.x)[1:4]     # (nx, ny, nz, nv)
gridSpacing(r::FenkarRun) = Float32(r.params["dx"])   # [cm]

"""
    parseFrames(str, run)

Parse a frame range `"a:b"` or `"a:s:b"` (1-based frame indices); `nothing` selects all frames.
"""
parseFrames(::Nothing, r::FenkarRun) = 1:nframes(r)
function parseFrames(s::AbstractString, r::FenkarRun)
    p = parse.(Int, split(s, ':'))
    frames = length(p) == 2 ? (p[1]:p[2]) : length(p) == 3 ? (p[1]:p[2]:p[3]) :
        error("frame range must be a:b or a:s:b, got \"$s\"")
    issubset(frames, 1:nframes(r)) || error("frames $frames outside 1:$(nframes(r))")
    return frames
end

"Uninitialised Float32 buffer for one frame, shape (nx, ny, nz, nv)."
allocFrame(r::FenkarRun) = Array{Float32, 4}(undef, frameShape(r)...)

"""
    readFrame!(x, run, k)
    readFrame!(x, dx, run, k)

Read frame `k` (and its time derivative) into preallocated arrays (any array or
view with nx*ny*nz*nv elements). HDF5.jl serializes library calls, so this is
safe to call from several threads.
"""
readFrame!(x, r::FenkarRun, k::Integer) = (copyto!(x, r.x[:, :, :, :, k]); nothing)
function readFrame!(x, dx, r::FenkarRun, k::Integer)
    copyto!(x, r.x[:, :, :, :, k])
    copyto!(dx, r.dxdt[:, :, :, :, k])
    return nothing
end

"""
    readFrames(run, frames; var = 1, z = 1, deriv = false)

Stack the (x, y) slice `z` of variable `var` (or its time derivative) over
`frames` into an `(nx, ny, length(frames))` array.
"""
function readFrames(r::FenkarRun, frames = 1:nframes(r); var = 1, z = 1, deriv = false)
    ds = deriv ? r.dxdt : r.x
    out = Array{Float32, 3}(undef, size(ds, 1), size(ds, 2), length(frames))
    for (i, k) in enumerate(frames)
        out[:, :, i] = ds[:, :, z, var, k]
    end
    return out
end

"Time series of all variables at grid point (i, j, k): `(length(frames), nv)` matrix."
readTrace(r::FenkarRun, i, j, k = 1, frames = 1:nframes(r); deriv = false) =
    permutedims((deriv ? r.dxdt : r.x)[i, j, k, :, frames], (2, 1))

"""
    mapFrames(f, run, frames = 1:nframes(run); derivs = true, progress = true)

Call `f(x, dx, k)` (or `f(x, k)` with `derivs = false`) for every frame `k`, in
parallel over `Threads.nthreads()` tasks (start julia with `-t auto`). Each task
has its own read buffers, so `f` must copy anything it keeps from `x`/`dx`.
Returns the results in frame order.
"""
function mapFrames(f, r::FenkarRun, frames = 1:nframes(r); derivs = true, progress = true)
    n = length(frames)
    results = Vector{Any}(undef, n)
    n == 0 && return results
    pbar = progress ? ProgressBar(total = n) : nothing
    plock = ReentrantLock()
    chunks = Iterators.partition(1:n, cld(n, Threads.nthreads()))
    tasks = map(chunks) do idx
        Threads.@spawn begin
            x = allocFrame(r)
            dx = derivs ? allocFrame(r) : nothing
            for i in idx
                k = frames[i]
                if derivs
                    readFrame!(x, dx, r, k)
                    results[i] = f(x, dx, k)
                else
                    readFrame!(x, r, k)
                    results[i] = f(x, k)
                end
                progress && lock(() -> update(pbar), plock)
            end
        end
    end
    foreach(wait, tasks)
    return identity.(results)   # narrow the element type
end

"Copy run parameters into group `name` of an output file/group, plus extra attributes."
function writeParams(parent, params::AbstractDict = Dict{String, Any}(); name = "params", extra...)
    g = create_group(parent, name)
    for (k, v) in params
        HDF5.attributes(g)[k] = v
    end
    for (k, v) in extra
        HDF5.attributes(g)[String(k)] = v
    end
    return g
end

"""
    writeTable(parent, name, mat; columns = nothing)

Write a matrix as dataset `name`, row-chunked with shuffle + deflate(4)
(lossless, ~1.3x smaller for sample tables). `columns` is stored as an attribute.
"""
function writeTable(parent, name::AbstractString, mat::AbstractMatrix; columns = nothing)
    if isempty(mat)
        parent[name] = mat
    else
        chunk = (min(size(mat, 1), 4096), size(mat, 2))
        d = create_dataset(parent, name, datatype(eltype(mat)), dataspace(size(mat));
            chunk = chunk, shuffle = true, deflate = 4)
        d[:, :] = mat
    end
    columns === nothing || (HDF5.attributes(parent[name])["columns"] = columns)
    return parent[name]
end
