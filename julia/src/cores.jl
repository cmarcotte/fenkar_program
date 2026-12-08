# ---------------------------------------------------------------------------
# Spiral-core tracking: cores are the intersections of the u = U_LEVEL and
# du/dt = DU_LEVEL contours of a 2-D slice.
# ---------------------------------------------------------------------------

const U_LEVEL = 0.5f0       # u contour level
const DU_LEVEL = 0.0f0      # du/dt contour level

"Marching-squares contour of a 2-D array at `level`, in grid units (index coordinates)."
levelSet(a::AbstractMatrix, level) = Makie.Contours.contours(axes(a, 1), axes(a, 2), a, [level])

# ---------------------------------------------------------------------------
# Intersections of two contour sets (e.g. Makie.Contours.contours output).
#
# Marching-squares contours of fields on the same grid consist of segments that
# each lie inside a single grid cell, so only segments in the same cell can
# intersect. Bucketing segments by cell makes this O(#segments) instead of
# O(#segments^2). `cs0`/`cs1` only need `.contours[i].lines[j].vertices`.
# ---------------------------------------------------------------------------
const Segment = NTuple{4, Float32}   # (x0, y0, x1, y1)

_cellkey(x0, y0, x1, y1) = (floor(Int32, (x0 + x1) / 2), floor(Int32, (y0 + y1) / 2))

function _segmentsByCell(cs)
    bins = Dict{NTuple{2, Int32}, Vector{Segment}}()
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

"""
    contourIntersections!(out, cs0, cs1, t...; tol = 1f-4)

Append the intersection point of every crossing segment pair to `out`, sorted.
Each point is (x, y), or (x, y, t...) when `t` is given. Parallel segments are skipped.

Segment endpoints are included (closed interval): a crossing exactly on a cell
edge is then found from both neighbouring cells, and the duplicate is removed.
Points closer than `tol` grid units are treated as the same crossing.
"""
function contourIntersections!(out::AbstractVector, cs0, cs1, t...; tol = 1f-4)
    b0 = _segmentsByCell(cs0)
    b1 = _segmentsByCell(cs1)
    found = NTuple{2, Float32}[]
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

"""
    findCores!(out, u, du, t...; u_level = U_LEVEL, du_level = DU_LEVEL)
    findCores(u, du; u_level = U_LEVEL, du_level = DU_LEVEL)

Spiral-core candidates of one 2-D slice: intersections of `u = u_level` and
`du = du_level`, as sorted (x, y[, t...]) points in grid units (index coordinates,
matching `heatmap!(ax, u)`).
"""
findCores!(out, u::AbstractMatrix, du::AbstractMatrix, t...; u_level = U_LEVEL, du_level = DU_LEVEL) =
    contourIntersections!(out, levelSet(u, Float32(u_level)), levelSet(du, Float32(du_level)), t...)

findCores(u::AbstractMatrix, du::AbstractMatrix; kw...) = findCores!(NTuple{2, Float32}[], u, du; kw...)

"""
    findCores(run, frames = 1:nframes(run); z = 1, kw...)

Cores of slice `z` of every frame, in parallel (see `mapFrames`), as
`(t [ms], x [cm], y [cm])` tuples in time order. `x`/`y` are grid units times the grid spacing.
"""
function findCores(r::FenkarRun, frames = 1:nframes(r); z = 1, progress = true, kw...)
    dh = gridSpacing(r)
    perFrame = mapFrames(r, frames; progress) do x, dx, k
        pts = findCores(view(x, :, :, z, 1), view(dx, :, :, z, 1); kw...)
        NTuple{3, Float32}[(r.t[k], p[1] * dh, p[2] * dh) for p in pts]
    end
    return reduce(vcat, perFrame; init = NTuple{3, Float32}[])
end
