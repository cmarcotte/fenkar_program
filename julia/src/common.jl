# Shared helpers for the analysis/plotting scripts in ../scripts.
# Include with:  include(joinpath(@__DIR__, "..", "src", "common.jl"))

# Top-level data directory (simulation output lives in data/out, written by
# `make -C fortran run`). Figures/movies/derived datasets are written to data/.
const DATA_DIR = normpath(joinpath(@__DIR__, "..", "..", "data"))
const OUT_DIR  = joinpath(DATA_DIR, "out")

# Read a Fortran unformatted state file written by write_state (x only).
# The leading Float32 is the Fortran record marker.
function readFile!(x, fname)
	open(fname,"r") do io
     gb = read(io, Float32)
     read!(io, x);
	end
	return nothing
end

# Read a state file written by write_state_der (x followed by dx/dt).
function readFile!(x, dx, fname)
	open(fname,"r") do io
		gb = read(io, Float32)
		read!(io, x);
		read!(io, dx);
	end
	return nothing
end
