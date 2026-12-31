# Analytic gradients of the PBE quadrature

The analytic quadrature gradient is active by default. An unset
`LIO_PBE_GRAD` and `LIO_PBE_GRAD=1` select the same implementation.
Set `LIO_PBE_GRAD=0` to restore the original gradient. Other explicit
values retain the legacy behavior. The option applies to LIO's internal pure PBE functional in restricted and unrestricted calculations on CPU and CUDA. It excludes PBE0, Libxc and other functionals. Level 3 now prunes inner shells. Use level 34 for the unpruned Fe-selective grid or 33 for uniform 194 directions. Short Sander pilots have run successfully. Long QM/MM trajectories still need validation.

After compiling LIO and activating its environment, compare both paths in separate directories with identical inputs. Run the following command for the new gradient and repeat with `LIO_PBE_GRAD=0` for the original gradient.

```bash
LIO_PBE_GRAD=1 "$LIOHOME/liosolo/liosolo" -i lio.in -c geom.xyz -v
```

## Regression test

Run `python3 test/test_pbe_gradient.py` from the repository root with the LIO environment active. The test requires Python 3 and the LIO basis sets. It compares gradients for restricted water, unrestricted water and triplet O₂ against central differences of converged SCF energies. The absolute tolerance of 1e-5 Hartree/bohr accommodates mixed precision and rounding in the force output.

## What the calculation differentiates

Each grid point contributes its weight times the XC energy density. At fixed density matrices and active lists, the gradient accounts for changes in the basis functions, motion of each point with its parent nucleus and changes in the normalized Becke weights. CPU and CUDA share the functional derivatives with respect to the densities and their spatial gradients. In open-shell calculations, correlation depends on the gradient of the total density, which includes the cross term between spin channels.

The option preserves the SCF procedure and Fock matrix construction. Checking the explicit XC derivative at fixed density and checking the total gradient against independent SCF energies test different properties. Changes in the electronic state, active lists or MM environment can affect the latter comparison. Sensitivity to molecular orientation may persist.

## Cost and limitations

CUDA reuses per-device storage for the two contractions per spin channel and for the weight response. Workspace grows with the product of grid points and local basis functions and with the square of the number of local centers. In mixed precision, work matrices use the basis function precision. Functional partial derivatives and final force accumulation use double precision. Runtime depends on molecular composition and point distribution. Benchmark your system before production use.
