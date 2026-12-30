PYTHON ?= python3
FC = gfortran
FFLAGS = -O3 -fdefault-real-8 -fallow-argument-mismatch -fbounds-check -fbacktrace
.PHONY: all test
all: build/tpr_ap.x
build/tpr_ap.x: $(wildcard native/srcs/* native_export/*.py) Makefile
	mkdir -p build
	cp native/srcs/* build/
	$(PYTHON) native_export/instrument.py build
	$(PYTHON) native_export/geometry.py build
	$(MAKE) -C build -j1 -B F90=$(FC) FFLAGS="$(FFLAGS)"
test:
	$(PYTHON) -m pytest -q
