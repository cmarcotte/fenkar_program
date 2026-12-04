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
make -C fortran run NTHREADS=48     # build and run; writes data/out/fenkar_*.dat
make -C fortran debug               # -O0 -g -fcheck=all, FP traps
make -C fortran profile             # -O2 -g, for perf/MAQAO
make -C fortran oneview             # MAQAO ONE View report (fortran/profiling/)
make -C fortran clean
make -C fortran help                # all targets and variables
```
Useful variables: `FC`, `BUILD=release|debug|profile`, `OPENMP=0|1`, `VECREPORT=1`
(vectorization report), `NTHREADS`, `RUNDIR` (run directory; output goes to `$RUNDIR/out`),
`EXTRA_FFLAGS`. `make run` sets `ulimit -s unlimited`, needed for large grids.

## Julia
```sh
julia --project=julia -e 'using Pkg; Pkg.instantiate()'   # once
julia --project=julia julia/scripts/readData_makie.jl
```
Scripts locate the data directory via `julia/src/common.jl`, so they can be run from any directory.
