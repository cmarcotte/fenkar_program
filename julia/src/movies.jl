# ---------------------------------------------------------------------------
# Makie helpers for figures and movies (backend-agnostic: scripts load GLMakie).
#
# A `FrameSource` owns the read buffers of a run and an Observable frame index;
# plots are bound to `field(src, ...)` and redrawn by `setFrame!` / `recordRun`:
#
#   src = FrameSource(run)
#   fig = Figure(); ax = Axis(fig[1, 1], aspect = DataAspect())
#   heatmap!(ax, field(src, 1); colormap = FIELD_COLORMAPS[1], colorrange = (0, 1))
#   coresOverlay!(ax, src)
#   timeLabel!(fig[0, 1], src)
#   recordRun(fig, src, "movie.mp4", 1:nframes(run))
# ---------------------------------------------------------------------------

const FIELD_LABELS = (L"u", L"v", L"w")
const FIELD_COLORMAPS = (:Oranges, :Purples, :Greens)
const DERIV_LABELS = (L"\dot{u}", L"\dot{v}", L"\dot{w}")
const DERIV_COLORMAPS = (:balance, :curl, :delta)

struct FrameSource
    run::FenkarRun
    x::Array{Float32, 4}
    dx::Union{Nothing, Array{Float32, 4}}
    k::Observable{Int}          # current frame index
    t::Observable{Float32}      # model time of the current frame [ms]
end

"""
    FrameSource(run; derivs = true, k = 1)

Frame buffers for `run` with Observable frame index `src.k` and time `src.t`,
loaded with frame `k`.
"""
function FrameSource(r::FenkarRun; derivs = true, k = 1)
    kobs = Observable(k)
    src = FrameSource(r, allocFrame(r), derivs ? allocFrame(r) : nothing, kobs, lift(i -> r.t[i], kobs))
    setFrame!(src, k)
    return src
end

"Load frame `k` into the buffers and update all plots bound to `src`."
function setFrame!(src::FrameSource, k::Integer)
    if src.dx === nothing
        readFrame!(src.x, src.run, k)
    else
        readFrame!(src.x, src.dx, src.run, k)
    end
    src.k[] = k
    return src
end

"""
    field(src, var; z = 1, deriv = false)

Observable copy of variable `var` (1:u, 2:v, 3:w) or its time derivative:
the (x, y) slice `z`, or the full (x, y, z) volume with `z = :`.
"""
function field(src::FrameSource, var::Integer; z = 1, deriv = false)
    a = deriv ? src.dx : src.x
    a === nothing && error("FrameSource was created with derivs = false")
    return lift(_ -> a[:, :, z, var], src.k)
end

"Title label `t = … [ms]` (relative to `t0`) bound to the frame time."
timeLabel!(pos, src::FrameSource; t0 = 0, fontsize = 24, kw...) =
    Label(pos; text = lift(t -> L"$t = %$(round(t - t0; digits = 2))$ [ms]", src.t), fontsize, kw...)

"Colorbar for variable `var` with the shared colormap and label."
function fieldColorbar!(pos, var::Integer; deriv = false, colorrange = deriv ? (-0.01, 0.01) : (0, 1), kw...)
    cmaps, labs = deriv ? (DERIV_COLORMAPS, DERIV_LABELS) : (FIELD_COLORMAPS, FIELD_LABELS)
    return Colorbar(pos; colormap = cmaps[var], colorrange, label = labs[var], kw...)
end

"""
    coresOverlay!(ax, src; z = 1, u_level = U_LEVEL, du_level = DU_LEVEL, ...)

Draw the `u = u_level` and `du = du_level` contours of slice `z` and mark
their intersections (the tracked cores), updated with the frame.
"""
function coresOverlay!(ax, src::FrameSource; z = 1, u_level = U_LEVEL, du_level = DU_LEVEL,
        ucolor = :black, ducolor = :white, corecolor = :cyan, linewidth = 2, markersize = 10)
    u = field(src, 1; z)
    du = field(src, 1; z, deriv = true)
    contour!(ax, u; levels = [u_level], color = ucolor, linewidth)
    contour!(ax, du; levels = [du_level], color = ducolor, linewidth)
    # lift from the frame index (not from u and du) so the cores are computed once per frame
    cores = lift(src.k) do _
        Point2f.(findCores(view(src.x, :, :, z, 1), view(src.dx, :, :, z, 1); u_level, du_level))
    end
    return scatter!(ax, cores; color = corecolor, markersize, strokewidth = 1, strokecolor = :black)
end

"Record `fig` to `path` (format from the extension), stepping `src` through `frames`."
function recordRun(fig, src::FrameSource, path::AbstractString, frames; framerate = 30, kw...)
    mkpath(dirname(abspath(path)))
    record(fig, path, ProgressBar(frames); framerate, kw...) do k
        setFrame!(src, k)
    end
    return path
end
