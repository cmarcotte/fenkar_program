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
julia/              analysis + plotting
  Project.toml, Manifest.toml
  src/common.jl       shared helpers (openRun/readFrame!, contourIntersections!, DATA_DIR, OUT_DIR)
  scripts/*.jl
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
Earlier versions wrote one Fortran unformatted file per frame (`fenkar_<nx>_<ny>_<nz>_<k>.dat`);
`readFile!` in `julia/src/common.jl` still reads those.

## Julia
```sh
julia --project=julia -e 'using Pkg; Pkg.instantiate()'   # once
julia -t auto --project=julia julia/scripts/sampling_turb_near_cores.jl
```
`sampling_turb_near_cores.jl` and `find_cores` in `readData_makie.jl` process frames in parallel,
so start Julia with threads (`-t auto` or `-t 8`).

Reading a run:
```julia
include("julia/src/common.jl")
openRun(runFile(512, 512, 1)) do run          # or openRun("path/to/run.h5")
    x = zeros(Float32, frameShape(run)); dx = similar(x)
    readFrame!(x, dx, run, 10)               # frame 10, at time run.t[10] ms
    run.params["dt_write"], run.params["uc"]  # any parameter
end
```
`sampling_turb_near_cores.jl [run.h5] [out.h5]` writes `/dat` (samples; column layout in its
`columns` attribute), `/params` (copied from the run) and `/sampling` (contour levels, source, frames).
Scripts locate the data directory via `julia/src/common.jl`, so they can be run from any directory.
