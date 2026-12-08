"""
    FenkarAnalysis

Shared analysis/plotting code for Fenton-Karma simulation runs (HDF5 files
written by `fortran/src/fenkar_h5.f90`):

  - `runs.jl`   opening runs, reading frames, threaded per-frame processing, writing outputs
  - `cores.jl`  spiral-core tracking via contour intersections
  - `movies.jl` backend-agnostic Makie helpers for figures and movies

The module only depends on Makie; scripts choose the backend (`using GLMakie`).
Use from the `julia/` project:  `julia --project=julia -e 'using FenkarAnalysis'`.
"""
module FenkarAnalysis

using HDF5, Makie, Printf, ProgressBars

include("runs.jl")
include("cores.jl")
include("movies.jl")

# runs.jl
export DATA_DIR, OUT_DIR, runFile, outputPath, parseFrames
export FenkarRun, openRun, nframes, frameShape, gridSpacing
export allocFrame, readFrame!, readFrames, readTrace, mapFrames
export readAttributes, writeParams, writeTable
# cores.jl
export U_LEVEL, DU_LEVEL, levelSet, contourIntersections!, findCores!, findCores
# movies.jl
export FIELD_LABELS, FIELD_COLORMAPS, DERIV_LABELS, DERIV_COLORMAPS
export FrameSource, setFrame!, field, timeLabel!, fieldColorbar!, coresOverlay!, recordRun

end
