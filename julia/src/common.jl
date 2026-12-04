# Shared helpers for the analysis/plotting scripts in ../scripts.
# Include with:  include(joinpath(@__DIR__, "..", "src", "common.jl"))

# Top-level data directory (simulation output lives in data/out, written by
# `make -C fortran run`). Figures/movies/derived datasets are written to data/.
const DATA_DIR = normpath(joinpath(@__DIR__, "..", "..", "data"))
const OUT_DIR  = joinpath(DATA_DIR, "out")

using HDF5

# ---------------------------------------------------------------------------
# Simulation runs (HDF5, one file per run, written by fortran/src/fenkar_h5.f90)
#
#   /x, /dxdt   Float32 (nx, ny, nz, nv, nframes)
#   /t          Float32 (nframes), model time of each frame [ms]
#   /params     attributes: model parameters (tsi ... ucsi, p) and numerics
#               (dt, dt_write, write_every, TT, t0, dx, D, nx, ny, nz, nv)
# ---------------------------------------------------------------------------

# Default path of the run file for a given grid size.
runFile(nx, ny, nz) = joinpath(OUT_DIR, "fenkar_$(nx)_$(ny)_$(nz).h5")

struct FenkarRun
	path::String
	file::HDF5.File
	x::HDF5.Dataset
	dxdt::HDF5.Dataset
	t::Vector{Float32}				# model time of each frame [ms]
	params::Dict{String,Any}		# all attributes of /params
end

# Read all attributes of an HDF5 object into a Dict.
readAttributes(obj) = Dict{String,Any}(k => read_attribute(obj, k) for k in keys(HDF5.attributes(obj)))

function openRun(path::AbstractString = runFile(512, 512, 1))
	f = h5open(path, "r")
	return FenkarRun(path, f, f["x"], f["dxdt"], read(f["t"]), readAttributes(f["params"]))
end
openRun(f::Function, args...) = (r = openRun(args...); try f(r) finally close(r) end)
Base.close(r::FenkarRun) = close(r.file)

nframes(r::FenkarRun) = length(r.t)
frameShape(r::FenkarRun) = size(r.x)[1:4]		# (nx, ny, nz, nv)

# Read frame k into preallocated arrays (any array or view with nx*ny*nz*nv elements).
# HDF5.jl serializes library calls, so this is safe to call from several threads.
readFrame!(x, r::FenkarRun, k::Integer) = (copyto!(x, r.x[:, :, :, :, k]); nothing)
function readFrame!(x, dx, r::FenkarRun, k::Integer)
	copyto!(x,  r.x[:, :, :, :, k])
	copyto!(dx, r.dxdt[:, :, :, :, k])
	return nothing
end

# Copy run parameters into group `name` of an output file/group, plus extra attributes.
function writeParams(parent, params::AbstractDict; name = "params", extra...)
	g = create_group(parent, name)
	for (k, v) in params
		HDF5.attributes(g)[k] = v
	end
	for (k, v) in extra
		HDF5.attributes(g)[String(k)] = v
	end
	return g
end

# ---------------------------------------------------------------------------
# Legacy: per-snapshot Fortran unformatted files (fenkar_<nx>_<ny>_<nz>_<k>.dat)
# written by earlier versions of the solver.
# ---------------------------------------------------------------------------

# Read a Fortran unformatted state file written by write_state (x only).
# The leading Float32 is the Fortran record marker.
function readFile!(x, fname)
	open(fname,"r") do io
     gb = read(io, Float32)
     read!(io, x);
	end
	return nothing
end

# Read a state file written by write_state_der (x followed by dx/dt).
function readFile!(x, dx, fname)
	open(fname,"r") do io
		gb = read(io, Float32)
		read!(io, x);
		read!(io, dx);
	end
	return nothing
end

# ---------------------------------------------------------------------------
# Intersections of two contour sets (e.g. Makie.Contours.contours output).
#
# Marching-squares contours of fields on the same grid consist of segments that
# each lie inside a single grid cell, so only segments in the same cell can
# intersect. Bucketing segments by cell makes this O(#segments) instead of
# O(#segments^2). `cs0`/`cs1` only need `.contours[i].lines[j].vertices`.
# ---------------------------------------------------------------------------
const Segment = NTuple{4,Float32}   # (x0, y0, x1, y1)

_cellkey(x0, y0, x1, y1) = (floor(Int32, (x0 + x1) / 2), floor(Int32, (y0 + y1) / 2))

function _segmentsByCell(cs)
	bins = Dict{NTuple{2,Int32}, Vector{Segment}}()
	for c in cs.contours, l in c.lines
		vs = l.vertices
		for i in 1:length(vs)-1
			x0, y0 = Float32(vs[i][1]), Float32(vs[i][2])
			x1, y1 = Float32(vs[i+1][1]), Float32(vs[i+1][2])
			push!(get!(Vector{Segment}, bins, _cellkey(x0, y0, x1, y1)), (x0, y0, x1, y1))
		end
	end
	return bins
end

# Append the intersection point of every crossing segment pair to `out`, sorted.
# Each point is (x, y), or (x, y, t) when `t` is given. Parallel segments are skipped.
#
# Segment endpoints are included (closed interval): a crossing exactly on a cell
# edge is then found from both neighbouring cells, and the duplicate is removed.
# Points closer than `tol` grid units are treated as the same crossing.
function contourIntersections!(out::AbstractVector, cs0, cs1, t...; tol = 1f-4)
	b0 = _segmentsByCell(cs0)
	b1 = _segmentsByCell(cs1)
	found = NTuple{2,Float32}[]
	for (cell, segs0) in b0
		segs1 = get(b1, cell, nothing)
		segs1 === nothing && continue
		for (px, py, px1, py1) in segs0, (qx, qy, qx1, qy1) in segs1
			rx, ry = px1 - px, py1 - py
			sx, sy = qx1 - qx, qy1 - qy
			den = rx * sy - ry * sx
			iszero(den) && continue
			a = ((qx - px) * sy - (qy - py) * sx) / den   # position along segment 0
			b = ((qx - px) * ry - (qy - py) * rx) / den   # position along segment 1
			if 0 <= a <= 1 && 0 <= b <= 1
				push!(found, (px + a * rx, py + a * ry))
			end
		end
	end
	sort!(found)
	for (i, p) in enumerate(found)
		# drop near-duplicates (same edge crossing found from two cells)
		any(j -> abs(found[j][1] - p[1]) <= tol && abs(found[j][2] - p[2]) <= tol,
			max(1, i - 4):i-1) && continue
		push!(out, (p..., t...))
	end
	return out
end
