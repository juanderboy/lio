LIO Project
============

[Install LIO on Ubuntu or WSL2 with CPU, GPU and Sander support](docs/instalacion.md)

Experimental [spherical bases in LIOsolo and Sander](liosolo/shell_pbe/README.md#shared-cpu-library)
are available with `bash install.sh --cpu --spherical`. Enable them per calculation
with `spherical=t`. Cartesian calculations remain the default.


[Analytic PBE quadrature gradients on CPU and CUDA](docs/pbe_gradient.md)

## Basis input checks

LIO checks orbital and fitting coverage independently for every QM center
before starting the SCF. For example, the bundled TZVP orbital table lacks
Fe. The DZVP orbital and DZVP Coulomb Fitting tables both include Fe.
For the current s/p/d implementation, each contracted function can contain
up to 13 primitives. A higher shell on an element absent from the molecule
does not prevent loading the table. ECP parameters are selected separately.

Run `python3 test/test_basis_reader.py` with gfortran to exercise both
input formats with bounds checking. After building LIOsolo and sourcing
the build environment, run `python3 test/test_basis_errors.py` to check
that missing bases and invalid ECP inputs stop the process before SCF.

## GPU memory for the XC grid

LIOsolo and Sander default to `free_global_memory=-2` in the `&lio`
namelist. This automatically caches grid data across SCF iterations up
to half of each GPU's total memory as reported by CUDA. LIO also limits
the cache to the estimated need and the available memory after workspace
and safety reserves. Groups that do not fit are recomputed.

The limit applies to the persistent XC cache. Total GPU memory use can
exceed 50% because integrals, temporary buffers and other workspaces
also require memory.

- `-1` keeps automatic sizing without the additional 50% ceiling.
- `0` disables persistent XC caching (the previous default).
- A positive fraction such as `0.5` requests that fraction of **free**
  GPU memory, subject to the existing safety reserves.

Rebuild LIO before using the new default. Older versions treat `-2`
like `-1`. Check the input summary and the verbose GPU cache budget.

### Adaptive GPU point blocking

Rebuild the GPU library. To override the default, set `LIO_XC_BLOCK_POINTS` in the environment
of LIOsolo or Sander. The setting is read on each partition rebuild.

- `0` or an empty value keeps the original partition.
- Unset or `auto` (default) enables selective blocking for internal pure PBE with the
  analytic gradient enabled. Other functionals and the legacy gradient
  keep the original partition in this mode.
- A positive multiple of 32, at least 256, sets a manual point limit
  for all GPU groups. For example, `16384` is useful for comparisons.

Automatic mode queries the least free GPU after trimming unused pool
blocks. It subtracts the global XC buffers, the cuSOLVER workspace and
384 MiB of headroom. Only GPU groups whose estimated working set exceeds
60% of this usable memory are split. The estimate includes local basis
and density storage, analytic PBE projections and Becke weight derivatives.
For each oversized group, the code targets at most 25% per tile, choosing
a power-of-two point limit starting at 256 and balancing the final tiles.
If the smallest limit exceeds the target but fits the 60% threshold, it
is used as a fallback. Insufficient space even at that limit raises an
error. These experimental thresholds do not guarantee that the entire
calculation fits in VRAM. Other allocations can change during a step.

Verbose output shows usable MiB and the group counts before and after
blocking. Each automatic split also reports the original point count,
local basis size, estimated MiB and chosen point limit. With no splits,
the existing cache budget is preserved. When automatic blocking occurs,
the budget reserves the estimated analytic workspace of the largest
remaining group as well.

The split takes place after basis screening and Becke weighting. Each
block keeps the original local basis, nuclei and weighted points. CPU
groups and the TD group merge path are unchanged. Smaller blocks reduce
temporary storage but duplicate group metadata and can increase launch
overhead. The persistent cache still follows `free_global_memory`.
For a low-memory baseline, set that namelist value to `0` and measure
peak GPU usage through the force evaluation.

Blocking changes the summation order in both Fock and force assembly.
Check SCF convergence, energies and forces for your system before using
it for dynamics. The experimental scope is ground-state PBE on CUDA.
Run `python3 test/test_xc_blocks.py` with the GPU build environment active
to compare closed- and open-shell gradients. The standalone host test
`test/test_xc_block_policy.cpp` checks the decision thresholds with a
C++11 compiler and requires no GPU.

## Integration grids

Both SCF grid settings default to level 3. All atoms use 50 Lebedev
directions on shells with radius strictly below 0.20 angstrom. At and
above that radius, Fe (Z = 26) uses 590 directions and other atoms use
194. Pruning leaves the radii and radial weights unchanged.

Mixed precision remains the default build configuration. Analytic
quadrature gradients are now the default for internal pure PBE on CPU
and CUDA, including open shells. Set `LIO_PBE_GRAD=0` to use the previous
gradient independently of the grid. PBE0 and Libxc are unaffected by
the gradient switch.

- Set `igrid=34, igrid2=34` for unpruned 590/194 shells (previous level 3).
- Set `igrid=2, igrid2=2` to reproduce the previous input defaults.
- Set `igrid=33, igrid2=33` for the previous level 3 radial grid with
  194 directions everywhere.
- Levels 0, 1, 2 and 4 retain their existing rules. Each omitted setting
  defaults independently to 3. Specify both to reproduce an earlier run.

Sander has its own namelist defaults. The fork's installer updates them in
the freshly extracted AmberTools26 source before building Sander. With an
older Sander executable, set both keywords explicitly to 3 and load the
updated LIO libraries. Check both values in the output. Record both grid
settings and the LIO revision when comparing trajectories across versions.

## Experimental adaptive CDIIS

Select adaptive CDIIS ([Chupin et al., Algorithm 4](https://doi.org/10.1051/m2an/2021069))
in the LIO input file. Add these entries to the existing `&lio` block:

```fortran
&lio
  conver_method = 7,
  ad_cdiis_delta = 0.01,
  ndiis = 15,
&end
```

Only `conver_method = 7` is required. The optional `ad_cdiis_delta`
defaults to 0.01 and must be strictly between zero and one. Larger
values discard history more aggressively. The existing `ndiis` setting
caps the history (at least one vector). Use `conver_method = 2` for
ordinary CDIIS, the default. Modes 1–6 ignore the adaptive threshold.
With Sander, place these settings in LIO's own input file (`lio.in`).

The history keeps the current Fock and the contiguous suffix of earlier
entries satisfying `delta * norm(previous) < norm(current)`, up to the
existing `ndiis` limit. Norms combine both spin channels before scaling.
Discarded entries stay out for the rest of the SCF. A single retained
entry uses the current Fock directly. The output reports the threshold
and each reduction in depth. SCF stopping criteria are unchanged.

To run the small open-shell regression from the repository root after
a GPU build, activate the build environment and run

```sh
gfortran -Ilioamber/obj test/test_ad_cdiis.f90 -Llioamber -llio-g2g -o /tmp/test_ad_cdiis
/tmp/test_ad_cdiis
```

## Overview

LIO is a Quantum Mechanical software based on _Density Functional Theory_ (DFT) and real time _Time Dependent Density Functional Theory_ (TD-DFT).

The most computationally intensive calculations are ported to use graphical processors which support CUDA
(e.g. Nvidia Maxwell, Fermi, Kepler and Tesla families).

REQUIREMENTS
------------

* LAPACK or INTEL MKL.
* GNU or INTEL C++ and Fortran Compiler.
* NVIDIA CUDA (for the GPU kernels).
* GNU Make.
* Libxc for LIO (optional).

COMPILATION
------------

The program can be compiled using the make command. The following options can be used to modify
compilation. For example, the following compiles the GPU kernels:

```
make cuda=1 cpu=0
```

When using Intel's ICC/MKL or NVIDIA's CUDA libraries, add them to LD\_LIBRARY\_PATH environment variable before compilation. Available options for compilation include:

* _cpu_: compile CPU kernels (default = 0).

* _cuda_: compile GPU kernels (when = 1) and CUBLAS subroutines (when = 2). Used by default (=1).

* _intel_: use INTEL compilers (when = 1) and INTEL MKL (when = 2). Not used by default (= 0).

* _analytics_: Enables diferent levels of debug information and profiling (default = 0, max = 4).

* _precision_: When precision = 1, compile everything in double precision (default = 0, hybrid precision).

* _libxc_: compile the application to use libxc library. Requires libxc for lio installed.

INSTALLATION
------------

Compilation will produce two dynamic libraries, which should be added to LD\_LIBRARY\_PATH and PATH environment variables.

  1. g2g/libg2g.so
  2. lioamber/liblio-g2g.so

Then set LIOHOME environment variable, pointing to LIO location.

INSTALLATION WITH AMBER
-----------------------

  1. Compile LIO as indicated above.
  2. Be sure to check (or edit if needed) the /src/configure2 file in AMBER so that liolibs variable correctly points to LIO library folders.
  3. Configure and compile AMBER with the -lio option (see Amber installation instructions).
  4. Done!

INSTALLATION WITH GROMACS
-------------------------

NOTE: GROMACS is not yet officially supported on the other side, but we have our own up-to-date Gromacs repository with the files needed.
  1. Compile LIO as indicated above.
  2. Compile GROMACS as usual, but changing compilation flags (see Gromacs installation instructions):
```
cmake -DGMX_GPU=0 -DGMX_THREAD_MPI=0 -DGMX_QMMM_PROGRAM="lio" -DLIO_LINK_FLAGS="-L/usr/lib -L/usr/lib64 -L/PATHTOLIOLIBRARIES -lg2g -llio-g2g"
```
  3. Done!

INSTALLATION WITH LIBXC
-----------------------
Currently there are two different implementations of the __Libxc__ library, the original version ([here](http://www.tddft.org/programs/libxc/download/)) who
runs all the functionals in __cpu__ and the modified version ([here](https://gitlab.com/eduarditoperez/libxc/tree/cuda-integration)) who
runs some functionals in __gpu__.
This version of Lio has support for both libraries depending on wich one you'll choose to use at runtime.
You can use this version of Lio with both, one of none of the __Libxc__ libraries. We'll recommend to have both installed.

In order to compile lio with libxc, follow the steps detailed below:

  1. Download the libxc [cpu](http://www.tddft.org/programs/libxc/download/) library. We recomend you to use libxc version 4.0.4.
  2. Compile and Install the __cpu__ library (follow Libxc install instructions).
  3. Download the libxc [gpu](https://gitlab.com/eduarditoperez/libxc/tree/cuda-integration) library.
  4. Compile and Install the library (follow the Libxc-gpu install [instructions](https://github.com/MALBECC/lio/wiki/Libxc-with-CUDA-support-installation-guide#instalation-guide)). Both the __gpu__ and __cpu__ libraries had to be installed in the same folder.
  5. In order for lio to compile with libxc, you'll need to create and export the following variable
```
LIBXC_HOME_CPU=points to the path where the libxc lib and include folders where installed in the file system ( on cpu mode )
LIBXC_HOME_GPU=points to the path where the libxc lib and include folders where installed in the file system ( on gpu mode )
```
  6. Go to the `Libxc` (gpu) installation folder and copy the next files into the `LIBXC_INCLUDES` folder defined in the step 5.
```
src/xc.h
src/xc_funcs.h
src/xc_funcs_removed.h
xc_version.h
```
  7. Libxc has 3 compilation options for lio, those are
```
libxc=0 - No libxc (DEFAULT - for backwards compatibility with lio)
libxc=1 - Use libxc in CPU mode
libxc=2 - Use libxc in GPU mode
```
  8. If you want to compile lio with libxc in GPU mode, type the following command
```
make cuda=1 libxc=2
```
  9. To validate the instalation, go to the `integration-test` folder located in `lio/test/` and run the command `make`, this will
compile and execute the integration test. After the execution of the test phase, you should see in the console:
```
Running gpu test...
gpu integration-test01:  0
gpu integration-test02:  0
gpu integration-test03:  0
Running cpu test...
cpu integration-test:  0
```
The `0` after each test means that the test ran without errors.

  9. To run the simulations using the functionals from libxc you'll have to add the following variables in the `*****.in` files:
```
file: agua.in

...
use_libxc=t
ex_functional_id=XXX
ec_functional_id=XXX
...
```
where `ex_functional_id` is the id for the exchange functional from libxc and `ec_funcional_id` is the id
for the correlation functional from libxc. You can see the list of available functionals for [gpu](https://github.com/MALBECC/lio/wiki/Libxc-available-functionals-for-GPU-version#functionals-for-gpu-version)
and the list of available functionals for [cpu](https://github.com/MALBECC/lio/wiki/Libxc-available-functionals-for-CPU#functionals-for-cpu-version).
Bare in mind that only the GGA functional's family are supported in this version of libxc for lio.


TESTS
-----

The test suite can be ran from the tests directory, each subfolder contains a "correr.sh" script which performs the test.


CONTRIBUTING
------------

Before contributing, make sure you have set up the git hooks for the project, and do read the wiki and workflow of the project.

PUBLICATIONS
------------

1. Matías A. Nitsche, Manuel Ferreria, Esteban E. Mocskos and Mariano C. González Lebrero, _GPU Accelerated Implementation of Density Functional Theory for Hybrid QM/MM Simulations_. J. Chem. Theory Comput., 2014, 10 (3), pp 959–967.

2.  Uriel N. Morzan, Francisco F. Ramírez, M. Belén Oviedo, Cristián G. Sánchez, Damián A. Scherlis and Mariano C. González Lebrero, _Electron dynamics in complex environments with real-time time dependent density functional theory in a QM-MM framework_. J. Chem. Phys. 140, 164105 (2014).

## Live SCF output

At verbosity 2 or higher, LIOsolo and Sander flush one row after each SCF
cycle. Follow the redirected LIOsolo output or Sander's md.out with tail -f.
The SCF number counts electronic solves, which may repeat within one MD step.
Step counts cycles within that solve. Energy and signed dE are in hartree.
The first dE is unavailable. dRho is the density change used by the solver.
DIIS error is the commutator residual when available. Time is elapsed wall
time per cycle in seconds, excluding initial guess preparation.

The footer distinguishes direct convergence, relaxed convergence and cycle
exhaustion. A relaxed stop can accept dRho above the displayed target.
Use verbose=4 for Cartesian timing details. Set LIO_SCF_OUTPUT=legacy to
restore the original convergence lines for older parsers. The decorative
style option retains its original output.

## Spherical CPU SCF profiling

Set `LIO_SCF_PROFILE=1` to write `scf_profile.tsv` in the working directory.
Use one directory per process. The first solve replaces the file and
subsequent frames append. No trace flag is required. The profiler stops
before gradients. For energy only, use LIOsolo with `writeforces=f`.

Cycle 0 covers preparation from the start of the spherical step. Times are
wall seconds. Within each cycle, `cycle_total` includes the stage timers
and profiling overhead. Rows starting with `xc.` break down `xc_total`
for local tiles only. The unassigned XC time includes gathering, scattering,
allocation and tile setup. The spin update includes diagonalization.
The initial guess includes any precomputation for dense grids.

RSS and peak RSS are process-wide snapshots in KiB from Linux procfs
(-1 if unavailable). Substages of local XC share the post-XC sampling
point. The array_bytes column describes selected array capacities, not
RSS increments. Zero means no payload reported. Grid counts the point,
weight, owner, raw weight and mask arrays. Integrals counts S, T, V and
the metric. Memo counts packed three-center values. Converger counts
the packed DIIS Fock and residual histories. For local XC, xc.ao reports
the largest tile of AO values and first derivatives. xc.density reports
the largest combined tile buffers for density, potential, work, rho and
derivatives. These exclude implicit compiler and BLAS temporaries.

### Parallel spherical XC tiles (CPU)

With `shell_local=t` and single-threaded OpenBLAS, LIO uses up to four
OpenMP workers for independent XC tiles by default. With multithreaded
OpenBLAS it traverses tiles in series. To request four workers explicitly, use

```sh
export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=1
export LIO_XC_TILE_THREADS=4
```

The requested worker count is capped at the OpenMP team size returned by
`omp_get_max_threads()`. Each worker holds its own temporary arrays for one
tile. Grid evaluation inside a parallel tile loop runs serially. The energy
and both spin potentials are accumulated in the original tile order.
Parallel tiles require single-threaded OpenBLAS. Set LIO_XC_TILE_THREADS
to 1 for the original serial tile traversal with OpenMP
inside large grid evaluations. The local XC gradient uses the same worker
count and merges private QM contributions in tile order. Each worker also
needs space for AO Hessians during force evaluation. Dense XC stays serial
over tiles. Geometry preparation distributes independent shell pairs and
full-grid Becke weights with OpenMP. Packed RI construction reuses normalized
shell coefficients and component maps within each build.

When gradients are requested, gradient.pairs, gradient.metric and gradient.xc
report elapsed seconds in the profile. Memory is sampled after the gradient
returns, so these rows share the same sampling point.

With profiling enabled, xc_total is elapsed wall time. In parallel mode
xc.worker.* rows sum the individual tile times across workers. These overlap
and cannot be added to or subtracted from wall time. Array capacities for
these rows refer to one tile, not to the entire team.

For a shared x86-64 cluster, build from a clean source tree with a common
instruction set. A native build on a newer host can fail on older nodes.
For example, with GNU compilers and pthread OpenBLAS, use

```sh
make cpu=1 cuda=0 spherical=1 precision=1 cpu_precision=1 ARCHFLAGS_CPU=-march=x86-64 ARCHFLAGS_FC="-march=x86-64 -mtune=generic" liosolo
```

Set OMP_NUM_THREADS to the CPUs assigned to the task and set
OPENBLAS_NUM_THREADS=1 after activating the environment. Leave
LIO_XC_TILE_THREADS unset for automatic selection. Check the linked BLAS
provider on the target node. The automatic policy queries OpenBLAS at
runtime. An OpenMP build of OpenBLAS may follow OMP_NUM_THREADS instead.
With LIO_SCF_PROFILE=1, the line "Spherical XC tile workers requested"
reports the selected count. If it is 1 with several CPUs available, check
the BLAS threading model before overriding the policy. A separate libblas
can resolve DGEMM independently of the OpenBLAS thread control functions.
Use a consistent BLAS provider built for the target CPU family.
