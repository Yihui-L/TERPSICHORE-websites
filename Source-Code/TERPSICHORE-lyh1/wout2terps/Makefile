FC := /dssg/opt/icelake/linux-centos8-icelake/gcc-11.2.0/openmpi-4.1.1-egtinuxvgdi5ovkxtghzb545kduqoagk/bin/mpif90

NETCDF_C := /dssg/opt/icelake/linux-centos8-icelake/gcc-11.2.0/netcdf-c-4.9.0-tcx4lh3swqywfa2jdt4yedmj7j6cwexk
NETCDF_FORTRAN := /dssg/opt/icelake/linux-centos8-icelake/gcc-11.2.0/netcdf-fortran-4.5.3-m23g5zxme62l6mxeptfhoqdhs3ufq3en

TARGET := wout2terps
SOURCE := wout2terps.f90

FFLAGS := -O2 -std=f2008 -fimplicit-none
INCLUDES := -I$(NETCDF_FORTRAN)/include -I$(NETCDF_C)/include
LIBS := -L$(NETCDF_FORTRAN)/lib -lnetcdff \
        -L$(NETCDF_C)/lib -lnetcdf

.PHONY: all clean

all: $(TARGET)

$(TARGET): $(SOURCE)
	$(FC) $(FFLAGS) $(INCLUDES) -o $@ $< $(LIBS)

clean:
	$(RM) $(TARGET) *.o *.mod
