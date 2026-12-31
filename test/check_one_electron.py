"""CPU shell integrals vs PySCF. Run python3 test/check_one_electron.py.

Requires gfortran, NumPy and PySCF. All coordinates are in bohr.
"""
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from pyscf import gto
from test_basis_reader import MODULES, ROOT

DRIVER = MODULES + """
#include "faint_cpu/hermite_integrals.f90"
#include "faint_cpu/one_electron.f90"
program probe
  use basis_subs
  use one_electron
  implicit none
  type(contracted_shell), allocatable :: sh(:)
  real(8), allocatable :: center(:,:), sites(:,:), charge(:), value(:,:,:)
  integer :: n,nnuc,nsites,i,j,k,np,nc,stat,unit,mode
  read(*,*) n,nnuc,nsites
  allocate(sh(n), center(3,n),sites(3,nsites),charge(nsites))
  do i=1,nsites
    read(*,*) sites(:,i), charge(i)
  enddo
  do i=1,n
    read(*,*) center(:,i),sh(i)%l,np,nc
    allocate(sh(i)%exponents(np),sh(i)%coefficients(np,nc))
    do k=1,np
      read(*,*) sh(i)%exponents(k),sh(i)%coefficients(k,:)
    enddo
  enddo
  open(newunit=unit,file="blocks",access="stream",form="unformatted",status="replace")
  do mode=0,1
    do i=1,n
      do j=1,n
        call one_electron_block(sh(i),sh(j),center(:,i),center(:,j),sites,charge,nnuc,mode==1,value,stat)
        if (stat /= 0) error stop "shell pair"
        write(unit) value
      enddo
    enddo
  enddo
  close(unit)
  call one_electron_block(sh(1),sh(1),center(:,1),center(:,1),sites,charge,nsites+1,.false.,value,stat)
  if (stat == 0 .or. allocated(value)) error stop "invalid nucleus count"
end program
"""


def cartesian_map(mol):
    order, scale = [], []
    for i in range(mol.nbas):
        l = mol.bas_angular(i)
        # libcint orders powers by descending x, then descending y.
        powers = [(l-y-z, y, z) for z in range(l+1) for y in range(l-z+1)]
        libcint = sorted(powers, reverse=True)
        factor = 1 if l < 2 else np.sqrt((2*l+1)/(4*np.pi))
        for _ in range(mol.bas_nctr(i)):
            offset = len(order)
            order.extend(offset + libcint.index(p) for p in powers)
            scale.extend([factor]*len(powers))
    return order, np.outer(scale, scale)


def check(tmp, label, atoms, basis, mm):
    mol = gto.M(atom=atoms, basis=basis, unit="Bohr", verbose=0, parse_arg=False,
                spin=sum(gto.charge(symbol) for symbol, _ in atoms) % 2)
    sites = list(zip(mol.atom_coords(), mol.atom_charges())) + mm
    lines = [f"{mol.nbas} {mol.natm} {len(sites)}"]
    for xyz, q in sites:
        lines.append(" ".join(map(str, [*xyz, q])))
    for i in range(mol.nbas):
        xyz = mol.atom_coord(mol.bas_atom(i))
        lines.append(" ".join(map(str, [*xyz, mol.bas_angular(i), mol.bas_nprim(i), mol.bas_nctr(i)])))
        for a, row in zip(mol.bas_exp(i), mol.bas_ctr_coeff(i)):
            lines.append(" ".join(map(str, [a, *row])))
    subprocess.run(["./probe"], input="\n".join(lines)+"\n", text=True, cwd=tmp, check=True)
    data = np.fromfile(tmp / "blocks")
    start = 0
    for cart in (True, False):
        suffix = "_cart" if cart else "_sph"
        refs = [mol.intor("int1e_" + op + suffix) for op in ("ovlp", "kin", "nuc")]
        ext = np.zeros_like(refs[0])
        for start_mm in range(0, len(mm), 64):
            xyz, q = zip(*mm[start_mm:start_mm+64])
            kernels = mol.intor("int1e_grids" + suffix, grids=np.asarray(xyz, dtype=float))
            ext -= np.einsum("i,ijk->jk", q, kernels)
        refs.append(ext)
        if cart:
            order, scale = cartesian_map(mol)
            refs = [r[np.ix_(order, order)]*scale for r in refs]
        loc = mol.ao_loc_nr(cart=cart)
        out = np.empty((4, loc[-1], loc[-1]))
        for a, b in zip(loc, loc[1:]):
            for c, d in zip(loc, loc[1:]):
                stop = start + 4*(b-a)*(d-c)
                out[:, a:b, c:d] = data[start:stop].reshape(4, d-c, b-a).transpose(0, 2, 1)
                start = stop
        print(label, suffix, mol.nbas**2, "pairs, max errors S T Vn Vm",
              np.max(abs(out-refs), axis=(1, 2)), flush=True)
        np.testing.assert_allclose(out, refs, atol=1e-10, rtol=1e-11, equal_nan=False)
    if start != len(data):
        raise ValueError("Unexpected trailing data")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as folder:
        tmp = Path(folder)
        (tmp / "probe.F90").write_text(DRIVER)
        subprocess.run(["gfortran", "-O2", "-fcheck=all", "-I", str(ROOT / "lioamber"),
                        "probe.F90", "-o", "probe"], cwd=tmp, check=True)
        f = [s for s in gto.basis.load("def2-svp", "Fe") if s[0] == 3]
        check(tmp, "Fe f", [("Fe", (0., 0., 0.))], {"Fe": f}, [])
        coords = np.array([[0.2, -0.7, 0.3], [2.8, 1.1, -0.6], [3.4, 2.6, 0.1]])
        charges = [(np.array([1.8, -2.3, 0.7]), 0.37), (np.array([-4., 1.5, 2.]), -0.62)]
        rotation = np.array([[1., 2., 2.], [2., 1., -2.], [-2., 2., -1.]])/3
        for basis in ("def2-svp", "def2-tzvp", "cc-pvdz"):
            for orient, rot in enumerate((np.eye(3), rotation)):
                check(tmp, f"{basis} orientation {orient}", list(zip(("Fe", "O", "H"), coords @ rot)), basis,
                      [(pos @ rot, q) for pos, q in charges])
        check(tmp, "diffuse g", [("O", coords[0]), ("H", coords[1])],
              {"O": [[4, [0.038, 0.8, 0.3], [1.2, -0.2, 0.9]]],
               "H": [[3, [0.6, 1.]]]}, charges)
        check(tmp, "water", list(zip(("O", "H", "H"), coords)), "def2-tzvp", charges)
        tetra = np.array([[1,1,1], [1,-1,-1], [-1,1,-1], [-1,-1,1]])*1.19
        check(tmp, "methane", [("C", (0.,0.,0.))]+[("H", p) for p in tetra], "def2-svp", charges)
        check(tmp, "H2S2", [("H", (-0.5,2.4,0.)), ("S", (0.,0.,0.)),
                            ("S", (3.9,0.,0.)), ("H", (4.4,0.,2.4))], "def2-tzvp", charges)
        # Bare point nuclei only. Ru and Xe exercise basis tables, not ECP operators.
        for element in ("Ni", "Cu", "Zn", "Ru", "Xe"):
            check(tmp, element+"-O (no ECP)", [(element, coords[0]), ("O", coords[1])],
                  "def2-tzvp", charges)
