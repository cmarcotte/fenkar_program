# Sample (u, v, w) and their time derivatives at uniformly random grid points
# of every frame of a 2-D run.
#
#   julia -t auto --project=julia julia/scripts/rand_sample_2d.jl run.h5 [out.h5] [frames]
#
# Output (HDF5, default data/<run>_rand_samp.h5): /pos (t [ms], x [cm], y [cm]),
# /fea (u, v, w, du, dv, dw), /params (run parameters). Plot with plot_rand_samples.jl.
using Printf, HDF5, FenkarAnalysis

const SAMPLE_FRACTION = 1e-3    # samples per frame, relative to nx*ny*nz*nv

function (@main)(ARGS)
    length(ARGS) >= 1 || error("usage: rand_sample_2d.jl <run.h5> [out.h5] [frames]")
    runPath = ARGS[1]
    outPath = get(ARGS, 2, outputPath(runPath, "rand_samp.h5"))

    openRun(runPath) do run
        frames = parseFrames(get(ARGS, 3, nothing), run)
        shape = frameShape(run)
        dh = gridSpacing(run)
        nsamples = round(Int, SAMPLE_FRACTION * prod(shape))

        perFrame = mapFrames(run, frames) do x, dx, k
            pos = Matrix{Float32}(undef, nsamples, 3)
            fea = Matrix{Float32}(undef, nsamples, 6)
            for n in 1:nsamples
                i, j = rand(1:shape[1]), rand(1:shape[2])
                pos[n, :] .= (run.t[k], dh * i, dh * j)
                fea[n, 1:3] .= x[i, j, 1, :]
                fea[n, 4:6] .= dx[i, j, 1, :]
            end
            (pos, fea)
        end

        h5open(outPath, "w") do f
            writeTable(f, "pos", reduce(vcat, first.(perFrame)); columns = "t, x, y; t in ms, x/y in cm")
            writeTable(f, "fea", reduce(vcat, last.(perFrame)); columns = "u, v, w, du, dv, dw")
            writeParams(f, run.params; source = abspath(run.path))
        end
        @printf("wrote %d samples to %s\n", nsamples * length(frames), outPath)
    end
    return nothing
end
