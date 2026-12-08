# Space-time picture of a 2-D run: the u isosurface over (x, y, t).
#
#   julia --project=julia julia/scripts/plot_spacetime.jl run.h5 [out.png] [frames]
#
# Output defaults to data/<run>_spacetime.png; frames default to the first 512.
using GLMakie, FenkarAnalysis

function (@main)(ARGS)
    length(ARGS) >= 1 || error("usage: plot_spacetime.jl <run.h5> [out.png] [frames]")
    runPath = ARGS[1]
    outPath = get(ARGS, 2, outputPath(runPath, "spacetime.png"))
    
    openRun(runPath) do run
        frames = length(ARGS) >= 3 ? parseFrames(ARGS[3], run) : 1:min(512, nframes(run))
        u = readFrames(run, frames)
        dh = gridSpacing(run)
        with_theme(theme_latexfonts()) do
            fig = Figure(size = (600, 1200))
            ax = Axis3(
                fig[1, 1],
                aspect = (1, 1, 4),
                xlabel = L"$x$ [cm]",
                ylabel = L"$y$ [cm]",
                zlabel = L"$t$ [s]",
            )
            volume!(
                ax,
                (0, size(u, 1) * dh),
                (0, size(u, 2) * dh),
                (run.t[first(frames)], run.t[last(frames)]) ./ 1000,
                u;
                algorithm = :mip,
                colormap = FIELD_COLORMAPS[1],
                colorrange = (0, 1),
            )
            hidedecorations!(ax, label = false)
            save(outPath, fig; px_per_unit = 4)
        end
    end
    println("wrote ", outPath)
    return nothing
end
