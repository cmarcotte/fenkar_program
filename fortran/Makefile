# Makefile for the OpenMP Fenton-Karma finite-difference solver.
#
#   make                  release build  -> build/release/fenkar (+ build/fenkar symlink)
#   make debug            bounds/FPE-checked build -> build/debug/fenkar
#   make profile          -O2 -g build for MAQAO/perf -> build/profile/fenkar
#   make run              build + run from $(RUNDIR) (writes $(RUNDIR)/out/fenkar_<nx>_<ny>_<nz>.h5)
#                         write interval in ms: make run INTERVAL=10 (default 5.0)
#   make help             list targets and variables
#
# Variables may be overridden on the command line, e.g.
#   make run NTHREADS=48 BUILD=release
#   make FC=gfortran-14 VECREPORT=1

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
FC        ?= gfortran
BUILD     ?= release
OPENMP    ?= 1
VECREPORT ?= 0
RUNDIR    ?= ../data

# Default thread count: physical cores sharing CPU0's L3 cache (e.g. one CCD on
# Ryzen). The 2D grid fits in cache, and spreading threads across L3 domains or
# onto SMT siblings was measured 2-3x slower. Falls back to nproc.
NTHREADS  ?= $(shell lscpu -p=CORE,CACHE 2>/dev/null | grep -v '^\#' | \
               awk -F'[,:]' 'NR==1{l3=$$NF} $$NF==l3{c[$$1]=1} END{if (length(c)) print length(c)}' \
               | grep . || nproc 2>/dev/null || echo 1)
# HDF5 write interval [ms], passed to the program as command-line argument 1.
INTERVAL  ?= 5.0
OMP_ENV   ?= OMP_PROC_BIND=close OMP_PLACES=cores

# `make` sets FC=f77 by default; treat that as "not set by the user".
ifeq ($(origin FC),default)
  FC := gfortran
endif

VALID_BUILDS := release debug profile
ifeq ($(filter $(BUILD),$(VALID_BUILDS)),)
  $(error BUILD must be one of: $(VALID_BUILDS) (got '$(BUILD)'))
endif

# ---------------------------------------------------------------------------
# Layout
# ---------------------------------------------------------------------------
SRCDIR   := src
BUILDDIR := build/$(BUILD)
TARGET   := $(BUILDDIR)/fenkar
LINK     := build/fenkar

# Order matters only for documentation; real ordering comes from the deps below.
SRCS := $(SRCDIR)/fenkar.f90 $(SRCDIR)/fenkar_h5.f90 $(SRCDIR)/main.f90
OBJS := $(patsubst $(SRCDIR)/%.f90,$(BUILDDIR)/%.o,$(SRCS))

# ---------------------------------------------------------------------------
# Flags
# ---------------------------------------------------------------------------
# -Wno-tabs: the sources are tab-indented.
FFLAGS_COMMON  := -ffree-line-length-none -Wall -Wno-tabs -J$(BUILDDIR)

FFLAGS_release := -Ofast -march=native -funroll-loops
FFLAGS_debug   := -O0 -g -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow -Wextra
FFLAGS_profile := -O2 -g -march=native -fno-omit-frame-pointer

FFLAGS  := $(FFLAGS_COMMON) $(FFLAGS_$(BUILD))
LDFLAGS ?=

# HDF5 (Fortran bindings). Defaults use pkg-config (Debian/Ubuntu: libhdf5-dev);
# on clusters, `module load hdf5` and override, e.g.
#   make HDF5_FFLAGS=-I$$HDF5_DIR/include HDF5_LIBS="-L$$HDF5_DIR/lib -lhdf5_fortran -lhdf5"
HDF5_PC     ?= $(firstword $(foreach p,hdf5-serial hdf5,$(shell pkg-config --exists $(p) 2>/dev/null && echo $(p))))
HDF5_FFLAGS ?= $(if $(HDF5_PC),$(shell pkg-config --cflags $(HDF5_PC)))
HDF5_LIBS   ?= $(if $(HDF5_PC),$(shell pkg-config --libs-only-L $(HDF5_PC))) -lhdf5_fortran -lhdf5
FFLAGS  += $(HDF5_FFLAGS)
LDFLAGS += $(HDF5_LIBS)

ifeq ($(OPENMP),1)
  FFLAGS  += -fopenmp
  LDFLAGS += -fopenmp
endif

ifeq ($(VECREPORT),1)
  FFLAGS += -fopt-info-vec-optimized
endif

# Allow extra user flags without clobbering the defaults: make EXTRA_FFLAGS=...
FFLAGS += $(EXTRA_FFLAGS)

# ---------------------------------------------------------------------------
# Rules
# ---------------------------------------------------------------------------
.DEFAULT_GOAL := all
.DELETE_ON_ERROR:
.PHONY: all release debug profile run oneview clean help

all: $(TARGET) $(LINK)

release debug profile:
	@$(MAKE) --no-print-directory BUILD=$@ all

$(TARGET): $(OBJS)
	$(FC) $(FFLAGS) -o $@ $^ $(LDFLAGS)

# Convenience symlink to the most recently built variant.
$(LINK): $(TARGET)
	ln -sfn $(BUILD)/fenkar $@

$(BUILDDIR)/%.o: $(SRCDIR)/%.f90 | $(BUILDDIR)
	$(FC) $(FFLAGS) -c -o $@ $<

# Module dependencies (the .mod files are written alongside the .o files in
# $(BUILDDIR)): fenkar_h5 USEs fenkar; main USEs fenkar and fenkar_h5.
$(BUILDDIR)/fenkar_h5.o: $(BUILDDIR)/fenkar.o
$(BUILDDIR)/main.o: $(BUILDDIR)/fenkar.o $(BUILDDIR)/fenkar_h5.o

# Rebuild everything if the Makefile (and thus flags) change.
$(OBJS): Makefile

$(BUILDDIR):
	mkdir -p $@

# Run from $(RUNDIR) so the program's hard-coded './out/' lands in $(RUNDIR)/out.
run: all
	mkdir -p $(RUNDIR)/out
	cd $(RUNDIR) && OMP_NUM_THREADS=$(NTHREADS) $(OMP_ENV) $(abspath $(TARGET)) $(INTERVAL)

# MAQAO ONE View report against the profile build.
oneview:
	@$(MAKE) --no-print-directory BUILD=profile all
	cd profiling && maqao oneview --create-report=one -c=./config.json \
		-xp=./exp_oneview --replace -dbg=1

clean:
	rm -rf build

help:
	@echo "Targets:"
	@echo "  all (default)  build BUILD variant -> build/<BUILD>/fenkar, symlink build/fenkar"
	@echo "  release        same as 'make BUILD=release'"
	@echo "  debug          checked build (-O0 -g -fcheck=all, FP traps)"
	@echo "  profile        -O2 -g build for profilers"
	@echo "  run            build and run from RUNDIR (output in RUNDIR/out; INTERVAL=5.0 ms)"
	@echo "  oneview        MAQAO ONE View report using profiling/config.json"
	@echo "  clean          remove build/"
	@echo ""
	@echo "Variables (current value):"
	@echo "  FC=$(FC)  BUILD=$(BUILD)  OPENMP=$(OPENMP)  VECREPORT=$(VECREPORT)"
	@echo "  NTHREADS=$(NTHREADS)  RUNDIR=$(RUNDIR)  EXTRA_FFLAGS=$(EXTRA_FFLAGS)  INTERVAL=$(INTERVAL)"
	@echo "  OMP_ENV=$(OMP_ENV)"
