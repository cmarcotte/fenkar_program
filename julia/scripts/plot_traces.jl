# Time series of u, v, w at one grid point.
#
#   julia --project=julia julia/scripts/plot_traces.jl run.h5 [out.png] [i,j[,k]] [frames]
#
# The grid point defaults to the centre of the domain; output to data/<run>_traces.png.
using GLMakie, FenkarAnalysis

function (@main)(ARGS)
    length(ARGS) >= 1 || error("usage: plot_traces.jl <run.h5> [out.png] [i,j[,k]] [frames]")
    runPath = ARGS[1]
    outPath = get(ARGS, 2, outputPath(runPath, "traces.png"))

    openRun(runPath) do run
        nx, ny, nz, _ = frameShape(run)
        ijk = length(ARGS) >= 3 ? parse.(Int, split(ARGS[3], ',')) : [cld(nx, 2), cld(ny, 2), cld(nz, 2)]
        length(ijk) == 2 && push!(ijk, 1)
        frames = parseFrames(get(ARGS, 4, nothing), run)
        tr = readTrace(run, ijk..., frames)
        ts = run.t[frames] .- run.t[first(frames)]
        with_theme(theme_latexfonts()) do
            fig = Figure(size = (1200, 400))
            ax = Axis(fig[1, 1]; xlabel = L"$t$ [ms]", title = "grid point $(Tuple(ijk))")
            for var in 1:3
                lines!(ax, ts, tr[:, var]; label = FIELD_LABELS[var])
            end
            axislegend(ax; orientation = :horizontal, framevisible = false)
            save(outPath, fig)
        end
    end
    println("wrote ", outPath)
    return nothing
end
