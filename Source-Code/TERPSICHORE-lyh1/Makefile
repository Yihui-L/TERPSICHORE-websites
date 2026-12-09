# Unified GCC build; original component Makefiles remain unchanged.
FC = gfortran
NF_CONFIG ?= nf-config
PYTHON ?= python3

SOLVER_FFLAGS ?= -fdefault-real-8 -O3 -fbacktrace -fallow-argument-mismatch -fbounds-check
CONVERTER_FC ?= $(FC)
CONVERTER_FFLAGS ?= -O2 -std=f2008 -fimplicit-none
NETCDF_FFLAGS ?= $(shell $(NF_CONFIG) --fflags)
NETCDF_LIBS ?= $(shell $(NF_CONFIG) --flibs)

.PHONY: all solver converter test clean

all: solver converter

solver:
	$(MAKE) -C srcs -j1 F90="$(FC)" FFLAGS="$(SOLVER_FFLAGS)"

converter:
	$(MAKE) -C wout2terps FC="$(CONVERTER_FC)" FFLAGS="$(CONVERTER_FFLAGS)" \
	  INCLUDES="$(NETCDF_FFLAGS)" LIBS="$(NETCDF_LIBS)"

test: solver
	$(PYTHON) tests/check_lyh1_benchmark.py

clean:
	$(MAKE) -C srcs -j1 clean
	$(MAKE) -C wout2terps clean
