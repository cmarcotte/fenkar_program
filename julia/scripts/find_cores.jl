# Track spiral cores (intersections of the u = U_LEVEL and du/dt = DU_LEVEL
# contours, see `findCores`) in every frame of a simulation run.
#
#   julia -t auto --project=julia julia/scripts/find_cores.jl run.h5 [out.h5] [frames]
#
# Output (HDF5, default data/<run>_cores.h5): /dat (n, 3) with columns
# t [ms], x [cm], y [cm]; /params (run parameters); /cores (levels, source, frames).
using Printf, HDF5, FenkarAnalysis

function (@main)(ARGS)
    length(ARGS) >= 1 || error("usage: find_cores.jl <run.h5> [out.h5] [frames]")
    runPath = ARGS[1]
    outPath = get(ARGS, 2, outputPath(runPath, "cores.h5"))

    openRun(runPath) do run
        frames = parseFrames(get(ARGS, 3, nothing), run)
        cores = findCores(run, frames)
        dat = [c[j] for c in cores, j in 1:3]
        h5open(outPath, "w") do f
            writeTable(f, "dat", dat; columns = "t, x, y; t in ms, x/y in cm")
            writeParams(f, run.params)
            writeParams(f; name = "cores", source = abspath(run.path),
                u_level = U_LEVEL, du_level = DU_LEVEL,
                first_frame = first(frames), last_frame = last(frames), nframes = length(frames))
        end
        @printf("wrote %d cores from %d frames to %s\n", length(cores), length(frames), outPath)
    end
    return nothing
end
