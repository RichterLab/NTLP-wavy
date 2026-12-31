ifeq ($(origin FC),default)
FC = mpiifort -fc=ifx
endif
FFLAGS = -O2 -i4 -r8 -assume byterecl -fpp -traceback

NF_CONFIG ?= nf-config
ifdef NETCDFBASE
NETCDF_FFLAGS ?= -I$(NETCDFBASE)/include
NETCDF_LIBS ?= -L$(NETCDFBASE)/lib -lnetcdff -lnetcdf
else
NETCDF_FFLAGS ?= $(shell $(NF_CONFIG) --fflags)
NETCDF_LIBS ?= $(shell $(NF_CONFIG) --flibs)
endif

MKL_FFLAGS ?= $(if $(MKLROOT),-I$(MKLROOT)/include/fftw)
MKL_LIBS ?= -qmkl

OBJECTS = fft.o modules.o netcdf_io.o viz_io.o probe_io.o droplets.o \
          subroutines.o waveSubs.o boundarySubs.o ioSubs.o les.o

lesmpi.a: $(OBJECTS)
	$(FC) $(FFLAGS) $(LDFLAGS) -o $@ $^ $(NETCDF_LIBS) $(MKL_LIBS) $(LDLIBS)

modules.o: modules.F
	$(FC) $(CPPFLAGS) $(FFLAGS) $(MKL_FFLAGS) -c $<

%.o: %.f
	$(FC) $(FFLAGS) -c $<

%.o: %.F
	$(FC) $(CPPFLAGS) $(FFLAGS) -c $<

%.o: %.f90
	$(FC) $(FFLAGS) $(NETCDF_FFLAGS) -c $<

# modules.F supplies the shared Fortran modules used by the solver.
netcdf_io.o viz_io.o probe_io.o droplets.o subroutines.o waveSubs.o boundarySubs.o ioSubs.o les.o: modules.o
les.o: netcdf_io.o viz_io.o probe_io.o droplets.o

.PHONY: clean
clean:
	$(RM) $(OBJECTS) *.mod lesmpi.a
