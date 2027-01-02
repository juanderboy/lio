# Standalone spherical CUDA orbital check

This probe evaluates normalized real spherical s through f functions on the
LIO level-3 water grid. It does not change the Cartesian driver or run an SCF.
Use a separate built spherical CPU tree from the same revision (including
Fortran modules and shared libraries), gfortran, GNU time, NumPy, PySCF and
nvcc. Set CPU to the absolute CPU build root and ARCH to the compute capability
without a decimal point. Run from an empty scratch directory.

```sh
CPU=/path/to/cpu/build ARCH=120 bash /path/to/lio/test/spherical_cuda/run.sh
```

The input water geometry uses the first three centers of 06_QMinPcharges
without external sites. CPU and PySCF use identical coordinates in bohr.
The native binary streams are test fixtures for the local host ABI.
The GPU receives one descriptor per contraction, normalized radial weights
and a sparse Cartesian-to-spherical transform. Output order is value, x, y,
z, xx, xy, xz, yy, yz, zz, with points contiguous within each AO plane.
No angular screening or exponential cutoff is applied.

* double uses double precision throughout.
* rounded computes in double and stores float, isolating output rounding.
* mixed keeps displacements, radial contractions and the s path in double.
  Higher angular polynomials and their final products use float storage and
  arithmetic.

The test compares every component against CPU, checks the CPU convention
against PySCF and exercises two shared d contractions and irregular tails.
The combined absolute and relative tolerances in check.py apply to this
orbital fixture only. They are not tolerances for forces or SCF convergence.
Guard bytes cover both output boundaries. They do not replace a memory checker.

Timings use one warm-up and 21 measured GPU launches per mode. Events measure
the kernel and transfers separately. Host wall time includes event recording
and synchronization. Byte counts include all explicit GPU buffers and guard
regions, excluding runtime context overhead. This dense probe downloads every
derivative for verification. It is not an end-to-end SCF benchmark.

## F1.6c: resident grid and group cache

Run the complete dense regression and the tiled test from a fresh directory:

```sh
CPU=/path/to/cpu/build ARCH=120 bash /path/to/lio/test/spherical_cuda/run_cache.sh
```

The cache test also links the CUDA driver and the real GlobalMemoryPool.
The CPU reference exports partition_grid tiles, weights, owners, raw weights,
local AO indices and a mixed RI storage estimate. The test uploads and reads
back immutable inputs once per frame. It checks each active AO and all ten
planes against dense CPU results before and after 21 timed warm passes.
The sequence is water, a 0.01 angstrom displacement of the first H along x,
then water again. Each geometry owns a new cache. The old cache must be
destroyed before reinitializing the pool or replacing any input buffer.

Policy 2 uses automatic mode (-2). Policy 1 limits the target to half the
requested bytes, 0 disables caching and 3 allows one tile. The cap exercises
logical rejection without exhausting the device. The runtime headroom includes
one worst-case tile, projected density, Fock, RI and QM gradient storage, plus
the pool cushion. Reserve OrbitalCache::metadata_bound separately at init.
The test checks the budget after every teardown.

Group admission uses tryAlloc for the full ten compact float planes. No
Cartesian vec4 padding or cached transposes are consumed at this stage.
Resident groups can share a launch. Rejected groups reuse a single buffer.
Consume its contents on the default stream before the next get(). The caller
supplies immutable device views and must keep them alive for the partition.
This test does not run SCF, density contractions, XC or force assembly.

Times are wall milliseconds. Upload includes synchronization per input for
diagnosis. Cold and warm passes include one final device synchronization,
excluding allocation, verification and download. Hits count subsequent
passes only. Total bytes are simultaneous explicit allocations including the
optional launch list. The signed free-memory delta is a driver snapshot,
sensitive to context initialization, allocation granularity and other clients.

## F1.6d: density and PBE at fixed spin matrices

Run from another empty directory with the dependencies above and cuBLAS:

```sh
CPU=/path/to/cpu/build ARCH=120 bash /path/to/lio/test/spherical_cuda/run_density.sh
```

The public cases are water and the S4 radical anion (first QM frame, without
MM charges). PySCF supplies occupied SAP orbitals in the def2-TZVP spherical
order without running an SCF. Both backends read the same two spin matrices.
For an optional DZVP heme check, set SH57_DIR to an absolute directory with
geometry (atom count, then 57 atomic numbers and Cartesian coordinates in
angstrom, no comment line) and density.bin (two consecutive symmetric
560 x 560 native float64 matrices, alpha then beta, in LIO AO order).
Keep molecular inputs and all generated binaries outside the checkout.

The test follows the Cartesian analytic open_project algorithm. It gathers
both spin matrices on device, projects the value plane with one SGEMM and
contracts values and three derivatives in double. Exactly equal spin matrices
share a projection. The spherical CPU PBE cutoff is used independently of
AO storage precision. Cartesian callers retain their original cutoff.
The 17 output planes per tile are two spin densities with their gradients,
eight weighted first partials and the unweighted local energy per volume.
The integrated energy is reduced on device. Empty tiles contribute zero.

The checker samples the first, middle and last point of every active AO
projection. It checks every density, density gradient, weighted partial and
local energy against shell_solver::xc. Mixed-precision fixture bounds use
absolute error divided by 1 + abs(reference), with 3e-6 for projections,
density, gradients and energy density, and 3e-7 for weighted partials.
Integrated tolerances are 2e-6 electrons per spin and 3e-6 hartree for XC.
These empirical regression bounds do not set SCF or force tolerances.
Automatic, half-target and disabled cache outputs must match byte for byte
on the same build and device. The warm time is the median of five passes
including any AO rebuilds and the final synchronization. It excludes setup,
copies for validation and the additional projection check. Explicit device
bytes exclude runtime and library workspaces. For memory checks, run
`compute-sanitizer --tool memcheck --error-exitcode 2 ../density 1`
inside a generated case. The same pass now also builds the XC matrix as described below. No forces are assembled.

## F1.6e: spin-resolved XC matrix

The run_density.sh regression also compares the XC matrices for these same
fixed input densities. The Fortran reference calls shell_solver::xc and
accumulates both spin matrices in tile order. The CUDA implementation uses
the CPU variational form of PBE. Each local column is weighted by half the
density partial times the orbital plus the dot product of the three gradient
partials and the orbital gradient. All partials already include grid weights.
The two spin blocks share one transposed cuBLAS product. The upper triangle
of M + transpose(M) is scattered by the historical gpu_scatter_rmm kernels
into a double buffer cleared once per pass. This includes doubling the
diagonal. Equal input spin matrices require one packed block.

The local product and weighted columns overwrite the density workspace
after its last use. A shared prefix of local row/column pairs covers all
tile sizes. The packed global locations are computed during symmetrization
from the resident AO map, avoiding per-tile quadratic index storage.
The former scalar factor kernels alone cannot represent gradient partials.

vxc.bin holds two full Fortran double matrices. gpu_vxc.bin holds the upper
triangles by row in LIO order, alpha before beta. check_density.py tests all
independent entries against CPU, exact closed-spin equality, and the symmetry
of the reference. Empirical mixed-precision regression bounds are 2e-6 hartree
maximum absolute error and 5e-8 hartree RMS per packed spin block. These
are matrix-element checks at fixed density, independent of SCF convergence.
The probe checks repeated passes with and without projection downloads.
All three cache settings must give identical packed bytes on the same device.
Times now include matrix assembly and the final synchronization.

## F1.6f: explicit PBE gradient at fixed density

Use the environment and optional SH57_DIR described above. Run from an empty
scratch directory. The script first runs the density and matrix regression.

```sh
CPU=/path/to/cpu/build ARCH=120 bash /path/to/lio/test/spherical_cuda/run_gradient.sh
```

The reference compiles the current shell_gradient module in scratch and
calls its xc_gradient routine on the same local tiles and 512-point chunks
as the CPU driver. It exports the zero-based AO centers and Becke radii.
gradient.bin and gpu_gradient.bin contain two consecutive arrays of three
doubles per QM atom. The first combines orbital displacement and grid
translation, the second is the partition-weight response. Their sum is
the explicit XC derivative dE/dR in hartree/bohr. Physical forces have the
opposite sign. This stage excludes nuclear, one-electron, RI-J and Pulay
terms and does not run an SCF or call Sander.

The gradient pass uses F1.6d projections before scratch reuse and skips
matrix construction. Weighted PBE partials enter the second projection and
the Hessian response once. A shared spin projection contributes twice for
equal densities. The historical moving-grid reduction and Becke kernels
use all QM centers, including those without active orbitals in a tile.
Site pairs are prepared once per geometry. Deferred batches of up to 16384
points reuse the projection workspace after the last tile. Empty tiles
leave zeros in the energy buffer. The optional direct mode processes the
weight response immediately on each tile.

The checker compares both terms and their sum component by component,
tests translation invariance and compares cache modes and direct evaluation.
Atomic reductions can change the last bits. A central difference displaces
one coordinate by +/- 1e-4 bohr, rebuilding the integration grid without
changing density coefficients. Small systems use the largest CPU component
and SH57 uses the largest Fe component. Limits are 2e-6 hartree/bohr for
the analytical and numerical comparisons, 1e-10 for translation and cache
agreement. For a single instrumented pass from a case directory run
`compute-sanitizer --tool memcheck --error-exitcode 2 ../gradient 1 once`.
The normal warm time is a median of five passes with a final synchronization.
It includes density, uncached orbitals and gradient evaluation. Explicit
bytes exclude the CUDA context and library workspaces.

## Experimental integrated SCF and total gradient

From an empty scratch directory, run the following with the repository root
in ROOT and the CUDA toolkit on PATH and the library search path.

```bash
ARCH=120 bash "$ROOT/test/spherical_cuda/scf/run.sh"
```

Set ARCH to the target compute capability without a decimal point. The pilot
was tested on an RTX 5070 with CUDA 13, GNU Fortran, OpenBLAS, GNU time,
NumPy and PySCF. It archives the local Git HEAD, builds a CPU reference,
then applies a test-only overlay to a second scratch tree. The overlay
depends on the current driver layout and GNU Fortran ABI. It is single-context
and requires local tiles. Normal builds and the source checkout stay unchanged.

The solver retains CPU SAP, CDIIS, restart, ASPC, RI-J, one-electron and
Pulay terms. The pilot uploads the spherical geometry once per solve,
reuses the ten-plane orbital cache across iterations, and returns XC energy,
packed spin matrices and explicit XC derivatives from CUDA. It uses mixed
precision for XC. Both builds print the effective SCF thresholds.

The check compares isolated water and the S4 radical anion with def2-TZVP,
then repeated and displaced water frames and independent checkpoint reloads.
It checks both thresholds at 1e-6, initial guesses, cycle counts, exit modes
and total gradient components within 2e-6 Eh/bohr. Inspect the reported
energy differences separately. On the initial system S4 differed by
+2.42e-6 Eh despite matching cycles. This remains under investigation.
Each case retains out, forces, time and scf_profile.tsv. Process RSS excludes
device memory. Cold water runs were slower on CUDA. Sander, MM forces,
device peak memory and cluster portability remain unverified.

### Optional spherical nuclear and MM attraction pilot

Use a new empty directory with the same environment as above.

```bash
ARCH=120 bash "$ROOT/test/spherical_cuda/scf/run.sh" --attraction
```

The extra overlay dispatches nuclear and external point-charge attraction
to CUDA. The historical level-4 path keeps kinetic and overlap integrals
on the CPU, batches 128 sites in shared memory and assigns a primitive
pair to each thread. This pilot follows that split. It launches one stream
per combined angular degree (0 through 6) while the CPU factors the
auxiliary metric. The Cartesian s/p/d output layout cannot represent the
spherical f shells, so the GPU returns compact Hermite derivatives in
double precision. The existing CPU code contracts and transforms them.

This experiment retains every primitive product with a nonzero spherical
prefactor, matching the current energy and gradient. Applying the historical
rmax=16 attraction cutoff alone changed the SH57 potential matrix by up
to 7.88e-4 Eh. Screening for the RI terms is unchanged. The new path is
limited to the scratch build and leaves the gradient implementation intact.

The extra matrix test includes f functions and checks the operator against
the unbatched CPU shell routine with 0, 1, 128 and 129 MM sites. Run
`compute-sanitizer --tool memcheck --error-exitcode 88 ./check_attraction`
in the same environment with the pilot libraries on LD_LIBRARY_PATH.
These checks do not establish agreement of independent QM/MM trajectories.

### Optional spherical pair gradients

Run `ARCH=120 bash "$ROOT/test/spherical_cuda/scf/run.sh" --pair-gradient`
from an empty scratch directory using the same toolchain. This includes
the attraction overlay. Normal builds and the two earlier test modes
keep their original gradient code.

For each lower-triangle shell pair the CPU transforms the converged spin
density and contracts both center derivatives into Hermite coefficients.
The GPU evaluates the nuclear and external charge response through f
orbitals, including the equal and opposite derivative at each site. RI-J
uses the forward primitive cutoff, a compact product list and the same
coefficients. Products with orbital angular momenta summing to at most
four and s/p/d auxiliary functions run on CUDA. The remaining RI terms,
overlap, kinetic, Pulay and metric derivatives stay on CPU. The existing
spherical XC gradient is unchanged.

The kernels use staged tiles of 128 sites, separate streams by derivative
degree, double reductions and a flat three-component output per site.
The pilot extends the adaptive Coulomb launch heuristic to MM tiles.
Reserve pair storage before admitting XC cache entries. The host and
device coefficient buffers scale with primitive count and angular order.
The test requires native double atomic addition (SM 6.0 or newer).

The extra fixed-state check compares the CPU and CUDA pair contributions
before metric and XC, including both sides of the 128-site boundary,
zero charges and a nonzero auxiliary fit. See pairs_base and pairs_pilot
in the scratch directory. This test omits SCF iteration and uses synthetic
symmetric spin matrices. To check device accesses run compute-sanitizer
with --tool memcheck and --error-exitcode 88 on ./check_pairs inside
pairs_pilot with the pilot libraries on LD_LIBRARY_PATH.
