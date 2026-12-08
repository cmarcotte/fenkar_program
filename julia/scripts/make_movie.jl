# Movies of a simulation run (GLMakie).
#
#   julia --project=julia julia/scripts/make_movie.jl <kind> run.h5 [out.mp4] [frames]
#
# kinds:
#   heatmaps  u, v, w heatmaps for z-slices 1:5:nz
#   volume    maximum-intensity projections of u, v, w (3-D runs)
#   cores     u heatmap with u = U_LEVEL, du = 0, dv = 0, dw = 0 contours and the tracked cores
#   phase     state-space arrows (u, v, w) -> (du, dv, dw) on a subsampled grid
#
# Output defaults to data/<run>_<kind>.mp4; `frames` is a range a:b or a:s:b.
using GLMakie, FenkarAnalysis

function heatmapsMovie(src; framerate = 30)
    nx, ny, nz, _ = frameShape(src.run)
    zs = 1:5:nz
    fig = Figure()
    for (j, z) in enumerate(zs), var in 1:3
        ax = Axis(fig[var, j], width = min(nx, 300), height = min(ny, 300), aspect = DataAspect(),
            title = var == 1 && nz > 1 ? L"$z = %$(round(z * gridSpacing(src.run); digits = 3))$ [cm]" : "")
        hidedecorations!(ax)
        heatmap!(ax, field(src, var; z); colormap = FIELD_COLORMAPS[var], colorrange = (0, 1))
    end
    for var in 1:3
        fieldColorbar!(fig[var, length(zs) + 1], var)
    end
    timeLabel!(fig[0, :], src)
    resize_to_layout!(fig)
    return fig, framerate
end

function volumeMovie(src; framerate = 30)
    fig = Figure(size = (1600, 600))
    for var in 1:3
        ax = Axis3(fig[1, var], aspect = :data, elevation = 0.75, azimuth = 2.65, perspectiveness = 0.2)
        hidedecorations!(ax)
        volume!(ax, field(src, var; z = :); algorithm = :mip, colormap = FIELD_COLORMAPS[var],
            colorrange = (0, 1), transparency = true)
        fieldColorbar!(fig[2, var], var; vertical = false, flipaxis = false)
    end
    timeLabel!(fig[0, :], src; fontsize = 32)
    return fig, framerate
end

function coresMovie(src; framerate = 60)
    fig = Figure(size = (800, 700))
    ax = Axis(fig[1, 1], aspect = DataAspect())
    hidedecorations!(ax)
    heatmap!(ax, field(src, 1); colormap = FIELD_COLORMAPS[1], colorrange = (0, 1))
    contour!(ax, field(src, 2; deriv = true); levels = [0.0], linewidth = 2, color = :purple)
    contour!(ax, field(src, 3; deriv = true); levels = [0.0], linestyle = :dash, color = :green)
    coresOverlay!(ax, src)
    fieldColorbar!(fig[1, 0], 1; flipaxis = false)
    timeLabel!(fig[0, :], src)
    return fig, framerate
end

function phaseMovie(src; framerate = 10, stride = 8)
    nx, ny = frameShape(src.run)[1:2]
    I = CartesianIndices((1:stride:nx, 1:stride:ny))
    pts = lift(_ -> [Point3f(src.x[i, j, 1, 1], src.x[i, j, 1, 2], src.x[i, j, 1, 3]) for (i, j) in Tuple.(I)][:], src.k)
    dirs = lift(_ -> [Vec3f(src.dx[i, j, 1, 1], src.dx[i, j, 1, 2], src.dx[i, j, 1, 3]) for (i, j) in Tuple.(I)][:], src.k)
    # speeds span orders of magnitude (upstroke vs. recovery): draw unit directions, colour by log speed
    logspeed = lift(d -> log10.(norm.(d) .+ 1f-12), dirs)
    unit = lift(d -> d ./ (norm.(d) .+ 1f-12), dirs)
    fig = Figure(size = (1200, 800))
    ax = Axis3(fig[1, 1], xlabel = FIELD_LABELS[1], ylabel = FIELD_LABELS[2], zlabel = FIELD_LABELS[3],
        limits = (0, 1, 0, 1, 0, 1))
    arrows3d!(ax, pts, unit; lengthscale = 0.03, color = logspeed, colormap = :viridis, colorrange = (-5, 0))
    Colorbar(fig[1, 2]; colormap = :viridis, colorrange = (-5, 0), label = L"\log_{10}|\dot{x}|")
    timeLabel!(fig[0, :], src)
    return fig, framerate
end

norm(v) = sqrt(sum(abs2, v))

const KINDS = Dict("heatmaps" => heatmapsMovie, "volume" => volumeMovie, "cores" => coresMovie, "phase" => phaseMovie)

function (@main)(ARGS)
    length(ARGS) >= 2 && haskey(KINDS, ARGS[1]) ||
        error("usage: make_movie.jl <$(join(sort!(collect(keys(KINDS))), '|'))> <run.h5> [out.mp4] [frames]")
    kind, runPath = ARGS[1], ARGS[2]
    outPath = get(ARGS, 3, outputPath(runPath, kind * ".mp4"))

    openRun(runPath) do run
        frames = parseFrames(get(ARGS, 4, nothing), run)
        src = FrameSource(run; k = first(frames))
        with_theme(theme_latexfonts()) do
            fig, framerate = KINDS[kind](src)
            recordRun(fig, src, outPath, frames; framerate)
        end
    end
    println("wrote ", outPath)
    return nothing
end
