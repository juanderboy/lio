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
