# Fortran Compiler and Flags
FC = gfortran
FFLAGS = -O3 -fPIC
#FFLAGS = -g -O0 -fPIC -fcheck=all -fbacktrace -Wall -finit-real=snan -finit-integer=-999999 -ffpe-trap=invalid,zero,overflow

# f2py command
F2PY = f2py

# Module name
MODULE_NAME = diskmodel

# Source files
FORTRAN_SRCS = quadpack.f \
               opkda2.f \
               mod_params_user.f90 \
               mod_disk.f90 \
               mod_routines.f90 \
               mod_rad.f90 \
               mod_nlte_cal.f90 \
	           mod_lines.f90 \
               mod_interface.f90 \
               wrapper.f90

# Targets
all: $(MODULE_NAME).so

# Build the Python extension module directly
$(MODULE_NAME).so: $(FORTRAN_SRCS) diskmodel.pyf
	$(F2PY) -c diskmodel.pyf $(FORTRAN_SRCS) --f90flags="$(FFLAGS)"

# Clean up build artifacts
clean:
	rm -f *.so *.mod *.o *.pyd fort.* out_*.d

