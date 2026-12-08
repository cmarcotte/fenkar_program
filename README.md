# fenkar_program
OpenMP parallelized 3D Fenton-Karma finite difference code. Not well optimized, but functions.

## Layout
```
fortran/            solver
  src/fenkar.f90      MODULE fenkar (model, grid size nx/ny/nz, dx, D)
  src/fenkar_h5.f90   MODULE fenkar_h5 (HDF5 output)
  src/main.f90        PROGRAM main (time loop, parameters)
  Makefile
  profiling/          MAQAO ONE View config
julia/              analysis + plotting: local package FenkarAnalysis
  Project.toml, Manifest.toml
  src/FenkarAnalysis.jl  module definition and exports
  src/runs.jl            reading runs (openRun, readFrame!, mapFrames, ...), writing outputs
  src/cores.jl           core tracking (contourIntersections!, findCores)
  src/movies.jl          Makie helpers (FrameSource, coresOverlay!, recordRun, ...)
  scripts/*.jl           command-line entry points
data/               simulation output (data/out/*.h5) and generated figures/movies (gitignored)
```

## Fortran
The grid size (`nx`, `ny`, `nz`) is a compile-time parameter in `fortran/src/fenkar.f90`;
time step, duration, write interval and model parameters are set in `fortran/src/main.f90`.
Requires the HDF5 Fortran library (Debian/Ubuntu: `sudo apt install libhdf5-dev`); the Makefile
finds it with `pkg-config`, or set `HDF5_FFLAGS`/`HDF5_LIBS` (e.g. after `module load hdf5`).

```sh
make -C fortran                     # release build -> fortran/build/release/fenkar
make -C fortran run                 # build and run; writes data/out/fenkar_<nx>_<ny>_<nz>.h5
make -C fortran debug               # -O0 -g -fcheck=all, FP traps
make -C fortran profile             # -O2 -g, for perf/MAQAO
make -C fortran oneview             # MAQAO ONE View report (fortran/profiling/)
make -C fortran clean
make -C fortran help                # all targets and variables
```
Useful variables: `FC`, `BUILD=release|debug|profile`, `OPENMP=0|1`, `VECREPORT=1`
(vectorization report), `NTHREADS`, `RUNDIR` (run directory; output goes to `$RUNDIR/out`),
`EXTRA_FFLAGS`, `OMP_ENV`.

`NTHREADS` defaults to the physical cores sharing one L3 cache (8 on a Ryzen 9 7950X), with
threads pinned via `OMP_PROC_BIND=close OMP_PLACES=cores`. For the 512x512 grid the state fits
in cache and the solver runs at ~0.1 ms/step on 4-8 threads; using more threads (crossing L3
domains or onto SMT siblings) was measured to be 2-3x slower. Larger 3D grids may benefit from
more threads: try `make run NTHREADS=16`.

### Output
One HDF5 file per run, `data/out/fenkar_<nx>_<ny>_<nz>.h5` (overwritten by the next run with
the same grid size), flushed after every frame so it can be read while the run is in progress:

| path      | contents |
|-----------|----------|
| `/x`      | state (u, v, w), `Float32 (nx, ny, nz, nv, nframes)` |
| `/dxdt`   | time derivative at the same instants, same shape |
| `/t`      | model time of each frame [ms] |
| `/params` | attributes: model parameters `tsi tv1m tv2m tvp twm twp td to tr xk uc uv ucsi` (and the vector `p`), numerics `dt dt_write write_every TT t0 dx D nx ny nz nv` |

Dimensions are listed in Fortran/Julia order; C and Python (h5py) see them reversed.

## Julia
The `julia/` directory is a local package, `FenkarAnalysis`. Scripts load it with `using FenkarAnalysis`
and are run from the repository root with `--project=julia`:
```sh
julia --project=julia -e 'using Pkg; Pkg.instantiate()'   # once
julia -t auto --project=julia julia/scripts/find_cores.jl data/out/fenkar_512_512_1.h5
```
Every script takes the run file first, then an optional output path (default `data/<run>_<suffix>`)
and an optional frame range `a:b` or `a:s:b` (default: all frames):

| script | output |
|--------|--------|
| `find_cores.jl run.h5 [out.h5] [frames]` | cores (`u = 0.5` / `du/dt = 0` contour intersections): `/dat` = t [ms], x [cm], y [cm] |
| `sampling_turb_near_cores.jl run.h5 [out.h5] [frames]` | 3x3 stencils of (u, v, w, du, dv, dw) at each core |
| `rand_sample_2d.jl run.h5 [out.h5] [frames]` | samples at random grid points: `/pos`, `/fea` |
| `plot_rand_samples.jl samples.h5 [out.png]` | space-time scatter of `rand_sample_2d.jl` output |
| `make_movie.jl <heatmaps\|volume\|cores\|phase> run.h5 [out.mp4] [frames]` | movie (GLMakie) |
| `plot_spacetime.jl run.h5 [out.png] [frames]` | u isosurface over (x, y, t) |
| `plot_traces.jl run.h5 [out.png] [i,j[,k]] [frames]` | u, v, w time series at one grid point |

The `find_cores`, `sampling` and `rand_sample` scripts process frames in parallel (`mapFrames`), so
start Julia with threads (`-t auto`). The HDF5 outputs contain `/params` (copied from the run) and
store the column layout of each table in a `columns` attribute.

Interactive use:
```julia
using FenkarAnalysis                          # julia --project=julia
openRun(runFile(512, 512, 1)) do run          # or openRun("path/to/run.h5")
    x = allocFrame(run); dx = allocFrame(run)
    readFrame!(x, dx, run, 10)                # frame 10, at time run.t[10] ms
    cores = findCores(x[:, :, 1, 1], dx[:, :, 1, 1])   # (x, y) in grid units
    run.params["dt_write"], run.params["uc"]  # any parameter
end
```
Movies bind Makie plots to a `FrameSource`; see the examples in `julia/src/movies.jl` and
`julia/scripts/make_movie.jl`. The module only depends on Makie; load `GLMakie` for rendering.
