# Space-time scatter plots of random samples written by rand_sample_2d.jl:
# one panel per feature (u, v, w and, if present, du, dv, dw).
#
#   julia --project=julia julia/scripts/plot_rand_samples.jl samples.h5 [out.png]
using HDF5, GLMakie, FenkarAnalysis

function (@main)(ARGS)
    length(ARGS) >= 1 || error("usage: plot_rand_samples.jl <samples.h5> [out.png]")
    inPath = ARGS[1]
    outPath = get(ARGS, 2, joinpath(dirname(abspath(inPath)), splitext(basename(inPath))[1] * ".png"))

    pos, fea = h5open(f -> (read(f["pos"]), read(f["fea"])), inPath)
    pts = [Point3f(p[1] / 1000, p[2], p[3]) for p in eachrow(pos)]     # (t [s], x, y)
    nfea = size(fea, 2)

    with_theme(theme_latexfonts()) do
        fig = Figure(size = (1300, 400 * cld(nfea, 3)))
        for n in 1:nfea
            row, col = 2 * cld(n, 3) - 1, mod1(n, 3)
            deriv = n > 3
            var = mod1(n, 3)
            colormap = (deriv ? DERIV_COLORMAPS : FIELD_COLORMAPS)[var]
            colorrange = deriv ? (-0.01, 0.01) : (0, 1)
            ax = Axis3(fig[row, col], aspect = :data, xlabel = L"$t$ [s]", ylabel = L"$x$ [cm]", zlabel = L"$y$ [cm]")
            scatter!(ax, pts; color = fea[:, n], colormap, colorrange,
                markersize = 2, strokewidth = 0, depthsorting = false, transparency = true)
            fieldColorbar!(fig[row + 1, col], var; deriv, colorrange, vertical = false, flipaxis = false)
        end
        save(outPath, fig; px_per_unit = 4)
    end
    println("wrote ", outPath)
    return nothing
end
