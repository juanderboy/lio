# Spherical shell PBE reference

This separate CPU executable tests small all-electron molecules with a native or supplied
grid and supplied initial spin densities. It uses the LIO shell reader, one-electron and
density-fitting libraries, and the internal open-spin PBE derivatives for both
singlets and open shells. The native solver builds its own Fock matrices,
diagonalizes them and applies commutator DIIS. The optional LIOsolo integration below uses the production
converger and supports analytic energy gradients on the full native grid.
The reference executable is separate. LIOsolo and Sander share the spherical
SCF and gradient implementation in liblio-g2g. ECPs and CUDA are unsupported.

## Shared CPU library

Run `bash install.sh --cpu --spherical --prefix "$HOME/lio_shells"` with a new
prefix, then `source "$HOME/lio_shells/activate.sh"`. Use a Sander executable
linked to this build. The installer also accepts its usual `--amber` option.
From the repository root, with PySCF installed, generate a combined orbital
and def2-universal-jfit file in the run directory. For example, run
`python3 tools/def2_basis.py H C N O S Fe --tzvp Fe -o heme.bas`.
This selects def2-SVP except on Fe. Use `--basis def2-tzvp` for all elements.
The generator accepts H through Kr and requires a new output file.

For Sander, select LIO in the QM/MM input, keep the usual empty `&lio &end`
group there and put the following in a separate lio.in in the run directory.
For example, for a closed-shell system using the file above, use

```text
&lio
 spherical=t, int_basis=f, basis_set='heme.bas',
 igrid=3, igrid2=3, nmax=150, ndiis=15, writeforces=f
/
```

Sander supplies the QM atoms, charge, coordinates and current MM sites.
Set open and nunp for an open shell. Leave shell_frames at one and omit
shell_save. The library returns gradients even with writeforces=f. Setting
it true also writes energy derivatives in Eh/bohr, QM first, then MM.
The Amber dipole output is a zero placeholder. Do not use it as an observable.
Short Sander tests cover interface behavior only.

### Initial density and convergence

The spherical driver uses a supplied electronic checkpoint first, then a
valid ASPC prediction from previous geometries. Without either, it builds
a starting density. This includes the first step of a fresh QM/MM run.
A coordinate and velocity restart alone does not supply SCF history.

Explicit `initial_guess=0` uses the core Hamiltonian. Experimental mode 2 reuses
the generalized Wolfsberg–Helmholtz guess. The spherical default (`initial_guess=3`) projects
a superposition of atomic potentials (SAP) into the existing Coulomb
fitting basis and uses the MEMO tables to screen the core for the initial
diagonalization only. The projection depends on the fitting basis and
integral cutoffs. The converged state can depend on the starting density,
especially for transition metals. Compare spin, energy and forces.

Source `liohome.sh` as usual. Cold starts automatically read
`$LIOHOME/dat/basis/sap_grasp_large.dat` (H through Xe). No guess options
or PySCF installation are required at runtime. Restarts and ASPC take priority.
The bundled data come from S. Lehtola's SAP_GRASP_LARGE version 1 (Basis Set
Exchange), exported via PySCF with `tools/sap_guess.py`. Each element block
contains exponents and signed screening charges for unit-integral Gaussians.
To override the table, set `sap_file='sap.dat'` and include every QM element.
For example, generate a subset with PySCF using
`python3 tools/sap_guess.py H C N O S Fe -o sap.dat`.
Run `python3 test/check_spherical_amber.py --sap --local`
to check cold starts and prediction at the regression test tolerances.

Spherical LIOsolo and Amber default to told=1.d-6 for the density change
and etold=1.d-6 hartree for the energy change. Both can be set explicitly
in &lio. LIO also checks the DIIS residual. At these defaults the shared
stationarity test permits a density change below 5.d-6 when the residual
is below 1.d-4 and the energy criterion is met. Setting told below 1.d-6
disables this alternative.

### Experimental atomic guesses (spherical CPU)

Modes 4 and 5 use neutral, spherically averaged atomic Hartree–Fock
orbitals from PySCF. They are LIO variants inspired by PAtom and PModel,
respectively. They do not reproduce a particular ORCA implementation.

Generate a reusable native binary table from the exact combined external
basis file produced by `tools/def2_basis.py` (def2-SVP or def2-TZVP,
def2-universal-jfit). Use the same byte order on both machines.

```sh
python3 tools/atomic_guess.py heme.bas -o atoms.dat
```

Set `int_basis=f, basis_set='heme.bas', atom_file='atoms.dat'` and select
one of the following options in the spherical &lio namelist.

* `initial_guess=4` solves an extended Hückel problem in the span of
  occupied neutral atomic orbitals. Diagonal elements are atomic orbital
  energies. Off-diagonal elements use their mean times overlap times
  1.75. The molecular occupations must fit this space. Point charges
  enter the subsequent SCF, not this Hückel matrix.
* `initial_guess=5` superposes neutral, spin-averaged atomic densities
  and builds the native PBE Kohn–Sham matrix once, including any external
  charges. Its eigenvectors are filled for the molecular charge and spin.
  Count this extra Coulomb and XC build when comparing iteration costs.

The table is checked against the full basis file on cold starts only.
Checkpoints and successful ASPC predictions bypass both methods. With
tracing enabled, `Spherical guess seconds` includes file reading and the
model build, excluding the offline atomic calculation and common setup.
Check spin, occupations and gradients when comparing different starts.

### Optional SCF diagnostics

Set `LIO_SPHERICAL_TRACE=1` to print one `SPH_SCF` header per geometry
and one row per iteration. E and the maximum absolute orthonormal
commutator elements (combined and per spin) describe the input density.
The gaps (Eh) come from the diagonalized effective Fock matrices. S2
uses the updated density. dRho is the shared convergence metric. The
first absolute energy change and unavailable spin channels or gaps
use -1. Depth counts selected DIIS vectors (zero for damping). Wall
seconds exclude the diagnostic S2 contractions, which add cost for
open shells. The final label distinguishes the direct density test
from the relaxed stationarity test. Leave tracing off for benchmarks.

The spherical driver accepts the default DIIS (conver_method=2) and
adaptive CDIIS (conver_method=7). The latter uses the existing LIO
ad_cdiis_delta threshold (default 0.01, strictly between zero and one).
Keep the convergence method fixed when comparing basis file formats.

For LIOsolo add natom and charge to that input and run
`"$LIOHOME/liosolo/liosolo" -i lio.in -c geom.xyz`. Alternatively use
int_basis=t with compatible installed basis_set and fitting_set tables
(or -bs and -fs with -spherical). Checkpoints require a combined external file.
Run `python3 test/check_spherical_amber.py` with NumPy and PySCF to compare
three Amber library calls per spin state against LIOsolo with changing MM lists.

## Opt-in spherical LIOsolo single points

Start from a clean CPU double build. From the repository root run

```sh
make -j4 liosolo cpu=1 cuda=0 precision=1 spherical=1
make -C liosolo/shell_pbe
export LIOHOME=$PWD OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
python3 test/check_spherical_liosolo.py liosolo/liosolo liosolo/shell_pbe/shell_pbe
python3 test/check_scf_frames.py
python3 test/check_shell_gradient.py
python3 test/check_shell_gradient.py --feoh
```

For a calculation, use short local input and coordinate names (20 characters
or fewer). Supply the LIO external basis file with orbital and auxiliary
blocks for each element. Mixed bases use the same format with different
orbital blocks per element, e.g. def2-TZVP for Fe and def2-SVP elsewhere.
The tests demonstrate generation from PySCF. No density file is needed.

```sh
"$LIOHOME/liosolo/liosolo" -spherical -i lio.in -c geom.xyz -b basis
```

For neutral sextet FeOH, an example lio.in is

```text
&lio
 natom=3, charge=0, open=.true., nunp=5,
 nmax=100, ndiis=15, told=1.d-6, etold=1.d-6,
 rmaxs=5, rmax=16
/
```

Use atomic numbers and Cartesian coordinates in angstrom. Only PBE
(iexch=9), grid 3/3, all-electron molecules and zero dynamics
steps are supported. The optional
&lionml group accepts ndyn_steps=0 and edyn_steps=0. Omit -spherical and leave spherical false
to run the standard driver. The spherical route uses its own restricted
namelist and SCF loop. It shares the one-electron guess, MEMO contractions,
DIIS, operator diagonalization, density construction and convergence check
with LIO. Both drivers accept convergence on the last permitted iteration.
The optional Cartesian linear search retains its separate extension of the
iteration budget. Spherical output includes the final alpha and beta
populations and determinant expectation value of S².

### Analytic gradients and external charges

Use `writeforces=.true.` with `shell_screen=.false.` and a full-rank
auxiliary metric. The LIOsolo file `forces` contains the **energy gradient**
dE/dR in Eh/bohr. Negate it to obtain physical forces. Each converged frame
writes one block with the one-based index and three Cartesian components
per site. The first block replaces any previous file. Check that the run
finished successfully before using the output.

For a single frame, set `nsol` to the number of external point charges.
Append that many lines to the QM coordinate records, each containing charge
in elementary charge units followed by x, y and z in angstrom. Use the
headerless format. The output follows input order, QM nuclei first. The
energy includes electron–site and nucleus–site interactions. Site–site
interactions and classical force-field terms are excluded.

The gradient includes nuclear repulsion, kinetic and electrostatic terms,
the energy-weighted overlap term, both RI-J integral and metric derivatives,
and the discrete PBE response of basis functions, moving points and normalized
Becke weights. The RI-J derivative uses the selected primitive pairs at the
current geometry. It does not differentiate threshold crossings or floating
point rounding. For numerical checks set `rmaxs=24,rmax=24` to keep retained
integrals in double precision and compare two displacement sizes. The test
also covers the default mixed MEMO tables on water. The gradient follows the
triangular orbital-pair traversal of Cartesian intsolG. It contracts the
density and both center derivatives before looping over point charges, and
prepares the fitted Hermite charges once per gradient. The attraction
term uses all sites, matching the spherical energy. With at least 64 external
sites, the CPU evaluates Hermite derivatives in batches of up to 64 sites
per worker, preserving the scalar order of accumulation. Smaller embeddings
and QM nuclei retain the scalar recurrence. The RI-J window is
unchanged. XC reuses the density projection and pair geometry for Becke
weights. With `LIO_SPHERICAL_TRACE=1`, separate wall times are printed for
the orbital pairs (including nuclear repulsion and setup), metric and XC.

The fixed-density test below compares the combined non-XC gradient with
central differences for two RI-J cutoffs. It includes multiple contractions,
s through f orbitals, s through g auxiliary shells and two external sites.
A second pass pads the same embedding with zero charges to compare scalar
and batched gradients, including a one-site tail.

To check individual integral derivatives from s through g after building,
run the following commands from the root with the LIO libraries active.

```sh
source liohome.sh
gfortran -Ilioamber/obj test/test_shell_derivatives.f90 -Llioamber -llio-g2g -o "${TMPDIR:-/tmp}/test_shell_derivatives"
"${TMPDIR:-/tmp}/test_shell_derivatives"
gfortran -Ilioamber/obj test/check_gradient_pairs.f90 -Llioamber -llio-g2g -o "${TMPDIR:-/tmp}/check_gradient_pairs"
"${TMPDIR:-/tmp}/check_gradient_pairs"
```

### Successive geometries and restart guesses

Set `shell_frames=6` in `&lio` to process six consecutive XYZ frames from
the coordinate file. Each frame needs an atom count, a comment line and
one line per atom with atomic number and three coordinates in angstrom.
Keep the same atom order throughout. The default of one frame also accepts
the original headerless format. For multiple frames, LIO rebuilds the grid
and integrals at each geometry and uses up to four converged densities for
ASPC prediction in the symmetric Löwdin basis. These are energy and optional gradient evaluations
at supplied coordinates. No nuclear propagation is performed.

Set `shell_save="last.bin"` to create a new file after the final frame
converges. Use `shell_restart="last.bin"` in a later run to initialize its
first frame. Choose a different output name when saving again. The file
stores one density per spin channel for unrestricted calculations or the
total density for restricted calculations. It does not restore DIIS or the
full ASPC history. Use the same native binary representation, atom order,
spin occupations and byte-identical basis file. The reader checks the
atomic numbers in sequence, so a permutation of identical atoms cannot be
detected. Cartesian restart files are incompatible.

For experimental local XC contractions, set `shell_local=t` in the spherical
CPU input. The default is false. The driver keeps all native grid points
and Becke weights and splits the longest spatial axis recursively into tiles
of at most 1024 points. A whole shell can be omitted when a conservative
bound for its values and first and second derivatives is below 1e-14
everywhere in a tile. This per-shell bound does not guarantee a given SCF
energy or gradient error. The SCF and gradient use the same active shells.
Tiles are rebuilt for each geometry. Local contractions change the summation
order. The local SCF retains AO values and first derivatives in grid order
up to 96 MiB, capped at one eighth of Linux MemAvailable and of the remaining
cgroup v2 memory when a finite limit is visible at /sys/fs/cgroup.
If MemAvailable is unavailable or the retained tiles would cover less than
one quarter of the AO payload, the driver recomputes all tiles. Other tiles
outside the budget are recomputed each cycle. The xc_cache profile row
reports the planned payload in bytes. The driver releases the cache before
gradients and evaluates Hessians only when needed.

Identical spin density matrices share the density projection. The XC matrix
is copied only when the two sets of PBE derivatives also match exactly.
Do not combine this option with shell_screen. Coulomb cutoffs are unchanged.

From the repository root, after activating the spherical build, run

```sh
python3 test/check_spherical_amber.py --local
python3 test/check_shell_gradient.py --local
```

The default evaluates all AO values on the native grid. shell_screen=.true.
enables experimental spatial selection. On mixed-basis FeOH the selected
grid with the historical Coulomb cutoffs exceeded the 1e-5 Eh energy
tolerance against PySCF. Test this option separately. Small grids cache up
to 256 MiB of AO values. Larger grids recompute tiles of up to 4096 points.
The 4 GiB MEMO limit only applies to the two integral tables. The spherical
LIOsolo energy uses the variational MEMO expression Ea - Eb/2. The isolated
validation executable reports the density contraction with J, which can
differ by rounding in mixed precision.

## Build and validate

From the repository root, with GNU Fortran, a C++14 compiler, OpenBLAS,
NumPy and PySCF installed, run

```sh
make -j4 liblio cpu=1 cuda=0 precision=1
make -C liosolo/shell_pbe
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 python3 test/check_shell_pbe.py liosolo/shell_pbe/shell_pbe
```

Append `--native` to the Python command to generate the level-3 grid in LIO
for both fixed-density and SCF runs. PySCF reads back the fixed-mode points
and weights. The dense reference uses GRIDLIO tables, twice Nr2, half Rm2,
50 directions below 0.20 angstrom, and 590 on Fe or 194 elsewhere outside
that radius. It uses the G2G CPU Becke kernel with all centers, discarding
only zero weights. Production G2G also uses spatial screening and local
center lists, so point counts need not match. Atomic numbers 1–54 are
supported by the radial tables.

By default the test prepares def2-SVP and def2-universal-J, a shared PySCF level-1 grid,
and MINAO spin densities for water and sextet FeF3. The Fe guess is polarized
before either SCF. Both DIIS histories include the first commutator.
The test first checks AO values, derivatives, spin densities,
their gradients, J, XC potential and XC energy at fixed density. Then the
two programs iterate independently. The comparison uses the same finite grid
to isolate implementation errors. It does not establish grid convergence.

## Spherical screening on the native grid

Use the second executable argument `screen` after `fixed` or `scf` to select
shells before evaluating AOs. The dense path remains the reference. The G2G
selector uses 8-bohr cubes, inner spheres covering the innermost 60% of radial
shells (rounded up), and the shared s/p/d criterion with cutoff 10.
For higher angular momenta, the outer radius bounds each normalized AO
and its first spatial derivatives by exp(-16) beyond the sphere. A retained
shell contributes its center to the local Becke list, even if all other
shells on that atom were excluded. The bound applies to the higher-l AO
mask only. Changes in Becke weights and s/p/d screening also affect XC.

The screening test compares fixed-density quantities and independent SCFs
against the dense native grid. PySCF checks the actual values and derivatives
on the screened grid. FeOH is a neutral sextet test geometry.

```sh
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
python3 test/check_shell_screen.py liosolo/shell_pbe/shell_pbe
python3 test/check_shell_screen.py liosolo/shell_pbe/shell_pbe --basis def2-tzvp
```

In screened fixed mode, `mask.bin` contains one signed byte per shell and
point, shell index varying fastest (1 active, 0 skipped). The AO arrays are
still dense. This path does not extend the legacy Cartesian driver or CUDA.

## Direct and packed Coulomb fitting

Append `direct` to `fixed` or `scf` to replace the dense three-center tensor
with two passes over orbital shell pairs and auxiliary shells. This works
with either grid and with `screen`. Each orbital shell accumulates its own
auxiliary RHS using triangular symmetry. The first pass is followed by one
global metric projection and the second pass builds the symmetric J matrix.
The metric is factored once per geometry. Three-center blocks are recomputed
twice per density. This is a low-memory reference for timing and validation.

Append `packed` instead of `direct` to build all three-center integrals
once per geometry in double precision. Each lower-triangular orbital pair
stores one contiguous vector of auxiliary integrals. Two BLAS matrix-vector
products per density use the same global metric projection as direct J.
Only off-diagonal density elements get a factor of two. No pairs are dropped.
The cache costs 4*n*(n+1)*m bytes for n orbitals and m auxiliaries and
counts toward the existing 1 GiB grid-mode limit.

Both `packed` and `memo` use the same CPU gather, BLAS contractions and
scatter as the production int3lu MEMO branch. The spherical builder uses
the LIO lower-triangle column order and retains the spectral metric solver
with its absolute 1e-10 cutoff. The Cartesian driver keeps its original
metric solver and GPU dispatch. The spherical driver runs on CPU only.

Use `memo` to test the int3mem primitive-product selection rule. With
x = alpha*beta*R_AB^2/(alpha+beta) in atomic units, x < rmaxs goes to
double and rmaxs <= x < rmax to single. Larger products in x are omitted.
A contracted pair can occur in both tables. The standalone defaults are
5 and 16. Use `memo rmax=32` to test a less aggressive cutoff. Compare
against `packed` before relying on a cutoff for a new basis or geometry.
The spherical driver evaluates each retained contribution in double before
casting the single table. Its reported Coulomb energy is half the density
contraction with the returned J, including any single-precision rounding.

For an isolated J calculation run `shell_pbe fit` (direct) or use
`shell_pbe fit packed` or `shell_pbe fit memo` (up to 4 GiB extra for the cache).
Each cached mode reports build time and five contractions of the same density separately.
Both modes report metric time. All timings are wall seconds.
Use a zero grid count and supply both spin densities as in native fixed mode.
The program skips grid generation, one-electron integrals and XC. The output
stream contains only the Coulomb energy followed by J(n,n) in Fortran order.
The 1 GiB fit check covers the metric, partial RHS and density/J matrices.
It excludes library workspace and temporary shell blocks.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4
python3 test/check_shell_fit.py liosolo/shell_pbe/shell_pbe
```

The test compares packed, direct and dense fits, repeats with a redundant auxiliary
and checks a water SCF. Append `--heme /path/to/qm.xyz` for a separate test
on the first frame of a neutral doublet with 57 centers (atomic numbers,
angstrom). This test supplies def2-TZVP for Fe and def2-SVP elsewhere through
the existing element blocks, with def2-universal-J throughout. It compares
against PySCF in auxiliary slabs using spin-normalized MINAO densities.
It does not read MM charges or restart a trajectory.

## Input and output

For PBE, run in a fresh working directory with the argument `fixed` or `scf`.
The executable reads these files and replaces `result.bin` on success.
Check the exit status before reading any result.

* `geometry` contains the atom count, point count and integer alpha and beta
  occupations on the first line, then Z and three coordinates in bohr per atom.
  Set the point count to zero to select the native grid. In this case
  `input.bin` contains only the initial densities. Fixed mode also writes
  `grid.bin` with points(3,ng) followed by weights(ng) as native float64.
* `basis` uses the external LIO format with interleaved orbital and auxiliary
  blocks. Order is atom, input shell, contraction and real spherical component
  (p in x,y,z order, higher shells in increasing m).
* `input.bin` is a native float64 stream in Fortran array order. It contains
  points(3,ng), weights(ng) and density(n,n,2), alpha first.
* `result.bin` starts with total, kinetic, electron-nuclear, Coulomb, XC and
  nuclear repulsion energies in hartree, then the determinant spin-square
  diagnostic (meaningful only for idempotent densities), density(n,n,2),
  J(n,n) and Vxc(n,n,2). Fixed mode appends rho(4,ng,2) and AO(ng,n,4).
  The four components are the value and three Cartesian derivatives.

The Coulomb metric retains eigenvalues above 1e-10. The solver rejects orbital
overlap eigenvalues below 1e-9. It requires energy changes below 1e-10 hartree
and maximum density changes and orthonormal commutator elements below 1e-7
within 100 iterations. The dense grid, metric and three-center tensor together
are limited to 1 GiB. Additional memory is required for work arrays.
