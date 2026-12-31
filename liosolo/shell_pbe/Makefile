# Build after make liblio cpu=1 cuda=0 precision=1 in the repository root.
ROOT ?= ../..
LIB := $(abspath $(ROOT)/lioamber)
FC = gfortran
FFLAGS = -O2 -fopenmp -fexternal-blas -fimplicit-none -Wall -Wimplicit-interface

shell_pbe: shell_model.f90 scf.f90 main.f90 pbe.o grid.o $(LIB)/liblio-g2g.so
	$(FC) $(FFLAGS) -I$(LIB)/obj $^ -Wl,-rpath,$(LIB) -lopenblas -lstdc++ -o $@

pbe.o: pbe.cpp $(wildcard $(ROOT)/g2g/pointxc/*.h)
	$(CXX) -O2 -std=c++14 -I$(ROOT)/g2g -DFULL_DOUBLE=1 -DGPU_KERNELS=0 -c $< -o $@

grid.o: grid.cpp $(ROOT)/g2g/shell_screen.h $(ROOT)/g2g/cpu/cpu_kernels.h $(ROOT)/g2g/lebedev_590.h
	$(CXX) -O2 -std=c++14 -I$(ROOT)/g2g -c $< -o $@
