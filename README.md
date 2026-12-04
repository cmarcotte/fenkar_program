# fenkar_program
OpenMP parallelized 3D Fenton-Karma finite difference code. Not well optimized, but functions.

## Layout
```
fortran/            solver
  src/fenkar.f90      MODULE fenkar (model, I/O, grid size nx/ny/nz)
  src/main.f90        PROGRAM main (time loop, parameters)
  Makefile
  profiling/          MAQAO ONE View config
julia/              analysis + plotting
  Project.toml, Manifest.toml
  src/common.jl       shared helpers (readFile!, DATA_DIR, OUT_DIR)
  scripts/*.jl
data/               simulation output (data/out/*.dat) and generated figures/movies (gitignored)
```

## Fortran
The grid size (`nx`, `ny`, `nz`) is a compile-time parameter in `fortran/src/fenkar.f90`;
time step, duration and model parameters are set in `fortran/src/main.f90`.

```sh
make -C fortran                     # release build -> fortran/build/release/fenkar
make -C fortran run                 # build and run; writes data/out/fenkar_*.dat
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

## Julia
```sh
julia --project=julia -e 'using Pkg; Pkg.instantiate()'   # once
julia -t auto --project=julia julia/scripts/sampling_turb_near_cores.jl
```
`sampling_turb_near_cores.jl` and `find_cores` in `readData_makie.jl` process frames in parallel,
so start Julia with threads (`-t auto` or `-t 8`).
Scripts locate the data directory via `julia/src/common.jl`, so they can be run from any directory.
