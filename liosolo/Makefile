################################################################################
# -lname tells the linker to look for external procedures in libname library.
#
# -Lpathname tells the linker to look for libraries in pathname.
#
# -Wl,-rpath='pathname' saves pathname inside the executable so it will look
# for libraries there at runtime
#
LIBS  =
LIBS += -Wl,-rpath='$$ORIGIN/../g2g' -L../g2g -lg2g
LIBS += -Wl,-rpath='$$ORIGIN/../lioamber' -L../lioamber -llio-g2g
ifneq ($(cuda),0)
LIBS += -L$(CUDA_HOME)/lib64 -lcudart -lcuda
endif


# -O3 (driver was previously unoptimized) + -Wl,-O1 (symbol hash table).
# No --as-needed: liosolo.o references no CUDA symbol directly (libg2g.so does),
# and ld's --as-needed ignores undefined refs from a shared lib, so it would
# drop a -lcudart that libg2g.so still needs transitively.
FLAGS = -fopenmp -O3 -Wl,-O1


################################################################################
ifeq ($(intel),1)
  FC    = ifort
  FLAGS+= -fpp
  LIBS += -module ../lioamber/obj -I../lioamber/obj
else ifeq ($(intel),2)
  FC    = ifort
  FLAGS+= -fpp
  LIBS += -module ../lioamber/obj -I../lioamber/obj
else
  FC    = gfortran
  FLAGS+= -cpp -fimplicit-none -Wimplicit-interface -Wunused-variable -Wunused-label
  LIBS += -I../lioamber/obj -J../lioamber/obj
endif

ifeq ($(xeon_phi),1)
  FLAGS+= -mmic
  LIBS += -Qoption,link,-rpath=/opt/intel/composer_xe_2013_sp1.3.174/mkl/lib/mic
  LIBS += -Qoption,link,-rpath=/opt/intel/composer_xe_2013_sp1.3.174/compiler/lib/mic/
endif


ifeq ($(magma),1)
  DEFINE += -Dmagma
  LIBS   += -L$(MAGMAROOT)/lib -lmagma
endif


################################################################################
.PHONY: all clean
all: liosolo liomd.x

ifeq ($(spherical),1)
ifneq ($(cpu):$(cuda):$(precision),1:0:1)
$(error Spherical LIOsolo requires cpu=1 cuda=0 precision=1)
endif
SHELL_SRC = shell_pbe/shell_model.f90 shell_pbe/scf.f90 shell_gradient.f90 spherical_cpu.f90
SHELL_OBJ = shell_pbe/pbe.o shell_pbe/grid.o
FLAGS += -DSPHERICAL_CPU -fexternal-blas
LIBS += -lopenblas -lstdc++
.PHONY: spherical_objects
spherical_objects:
	$(MAKE) -C shell_pbe pbe.o grid.o
liosolo: spherical_objects
endif

.PHONY: liosolo
liosolo: liosolo.f90 ../lioamber/liblio-g2g.so $(SHELL_SRC)
	$(FC) $(SHELL_SRC) liosolo.f90 $(SHELL_OBJ) -o $@ $(FLAGS) $(LIBS)

liomd.x: liomd.f90 ../lioamber/liblio-g2g.so
	$(FC) $< -o $@ $(FLAGS) $(LIBS)

clean:
	rm -rf liosolo liomd.x

################################################################################
