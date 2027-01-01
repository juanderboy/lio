"""Exercise LIO's public Amber calls without requiring an Amber installation."""
import argparse
import os
from pathlib import Path
import subprocess
import tempfile
import sys

import numpy as np
from check_shell_pbe import AUX, block

HOME = Path(os.environ["LIOHOME"]).resolve()
LIB = HOME/"lioamber"
DRIVER = """
program amber_frames
   use lio_interface, only: scf_in,dft_get_qm_forces,dft_get_mm_forces,lio_finalize
   implicit none
   character(20) :: input
   integer :: n,i,k
   real(8) :: qm(3,3),mm(4,2),energy,dip(3),g(3,3),gm(3,2)
   logical :: excited,lj
   input="lio.in"
   call init_lio_amber_new(3,[8,1,1],2,0,0.001d0,input,excited,lj)
   if (excited.or.lj) error stop "unexpected Amber mode"
   open(41,file="result")
   do k=1,3
      read(*,*) n
      read(*,*) qm
      if (n>0) read(*,*) mm(:,:n)
      call scf_in(energy,qm,mm,n,dip)
      call dft_get_qm_forces(g)
      call dft_get_mm_forces(gm,g)
      write(41,*) energy
      do i=1,3
         write(41,*) g(:,i)
      enddo
      do i=1,n
         write(41,*) gm(:,i)
      enddo
   enddo
   close(41)
   call lio_finalize()
end program
"""


def check(folder, unpaired, method, local, sap, atomic=None):
    (folder/"probe.f90").write_text(DRIVER)
    subprocess.run(["gfortran", "-I"+str(LIB/"obj"), "probe.f90", "-L"+str(LIB),
                    "-llio-g2g", "-o", "probe"], cwd=folder, check=True)
    orb = "".join("gaussian\n"+block(i,"def2-tzvp") for i in (1,8))
    aux = "".join("gaussian\n"+block(i,AUX) for i in (1,8))
    basis = "".join("gaussian\n"+block(i,"def2-tzvp")+block(i,AUX) for i in (1,8))
    (folder/"water.bas").write_text(basis+"endbasis\n")
    opts = "spherical=t,int_basis=f,basis_set='water.bas',igrid=3,igrid2=3,ndiis=15"
    spin = f"open=t,nunp={unpaired}," if unpaired else ""
    spin += f"conver_method={method}," if method else ""
    if sap:
        subprocess.run([sys.executable, str(Path(__file__).resolve().parents[1]/"tools/sap_guess.py"),
                        "H", "O", "-o", "sap.dat"], cwd=folder, check=True)
        spin += "initial_guess=3,sap_file='sap.dat',"
    if atomic:
        subprocess.run([sys.executable, str(Path(__file__).resolve().parents[1]/"tools/atomic_guess.py"),
                        "water.bas", "-o", "atoms.dat"], cwd=folder, check=True)
        spin += f"initial_guess={atomic},atom_file='atoms.dat',"
    # Compare gradients across warm and cold starts at the standard SCF thresholds.
    spin += "told=1.d-6,etold=1.d-6,"
    opts = spin + opts
    if local:
        opts += ",shell_local=t"
    inp = folder/"lio.in"
    inp.write_text(f"&lio {opts} /\n")
    sites = [[2.4,.3,.2,.45],[.1,-2.1,.4,-.32]]
    frames = []
    stream = []
    for k,n in enumerate([2,0,1]):
        xyz = [[0,0,0],[0,-.757,.587],[0,.757,.587+.001*k]]
        frames.append((xyz,sites[:n]))
        stream.append(str(n))
        stream.extend(" ".join(map(str,row)) for row in xyz+sites[:n])
    probe = subprocess.run(["./probe"], cwd=folder, input="\n".join(stream)+"\n",text=True,check=True,stdout=subprocess.PIPE)
    assert probe.stdout.count("Spherical cold start initial_guess=")==1, probe.stdout
    if not atomic:
        assert "Spherical cold start initial_guess=3" in probe.stdout
    if atomic:
        assert f"Spherical cold start initial_guess={atomic}" in probe.stdout
    rows = [line.split() for line in probe.stdout.splitlines() if line.startswith("SPH_SCF ")]
    if os.environ.get("LIO_SPHERICAL_TRACE") == "1":
        assert sum(row[1] == "iter" for row in rows) == len(frames)
        steps = [row for row in rows if row[1] != "iter"]
        assert sum(row[-1] in ("direct", "relaxed") for row in steps) == len(frames)
        for row in steps:
            assert len(row) == 14 and np.isfinite(np.array(row[2:-1], float)).all()
            assert float(row[5]) == max(float(row[6]), float(row[7]))
            assert 0 <= int(row[11]) <= min(int(row[1]), 15)
            assert (float(row[3]) == -1) == (row[1] == "1")
    else:
        assert not rows
    results = iter((folder/"result").read_text().splitlines())
    solo = [HOME/"liosolo/liosolo","-i","lio.in","-c","geom.xyz"]
    for k,(xyz,mm) in enumerate(frames):
        coords = [[i,*r] for i,r in zip([8,1,1],xyz)]+[[q,x,y,z] for x,y,z,q in mm]
        (folder/"geom.xyz").write_text("".join(" ".join(map(str,row))+"\n" for row in coords))
        inp.write_text(f"&lio {opts},natom=3,nsol={len(mm)},writeforces=t /\n")
        out = subprocess.check_output(solo,cwd=folder,text=True)
        energy = float(out.split("Spherical PBE energy (Eh)")[1].split()[0])
        grad = np.loadtxt(folder/"forces")[:,1:]
        e = float(next(results))
        g = np.array([list(map(float,next(results).split())) for _ in coords])
        print("frame",k,"MM",len(mm),"delta E",abs(e-energy),"max delta gradient",abs(g-grad).max())
        np.testing.assert_allclose(e,energy,rtol=0,atol=1e-7)
        np.testing.assert_allclose(g,grad,rtol=0,atol=2e-6)
        if k==0 and atomic:
            # Atomic guesses require an external basis. Compare dense and tiled
            # integration using that same basis and reject mismatched tables.
            inp.write_text(inp.read_text().replace(",shell_local=t", ""))
            dense = subprocess.check_output(solo, cwd=folder, text=True)
            np.testing.assert_allclose(float(dense.split("Spherical PBE energy (Eh)")[1].split()[0]),
                                       energy, rtol=0, atol=1e-9)
            np.testing.assert_allclose(np.loadtxt(folder/"forces")[:,1:],grad,rtol=0,atol=1e-8)
            table = folder/"atoms.dat"
            original = table.read_bytes()
            table.write_bytes(original[:12]+b"X"+original[13:])
            bad = subprocess.run(solo, cwd=folder, capture_output=True, text=True)
            assert bad.returncode and "basis mismatch" in bad.stderr
            table.write_bytes(original)
        elif k==0:
            root = folder/"dat/basis"
            (root/"fitting").mkdir(parents=True)
            (root/"sap_grasp_large.dat").symlink_to(HOME/"dat/basis/sap_grasp_large.dat")
            (root/"orb").write_text(orb+"endbasis\n")
            (root/"fitting/fit").write_text(aux+"endbasis\n")
            inp.write_text(f"&lio {spin}natom=3,nsol=2,writeforces=t /\n")
            named = subprocess.check_output(solo+["-spherical","-bs","orb","-fs","fit"],
                                            env=dict(os.environ,LIOHOME=str(folder)),cwd=folder,text=True)
            np.testing.assert_allclose(float(named.split("Spherical PBE energy (Eh)")[1].split()[0]),
                                       energy,rtol=0,atol=1e-9)
            np.testing.assert_allclose(np.loadtxt(folder/"forces")[:,1:],grad,rtol=0,atol=1e-8)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--local", action="store_true", help="Compare local XC with dense named tables")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--atomic", type=int, choices=(4,5), help="Atomic Huckel or model potential")
    group.add_argument("--sap", action="store_true", help="Check SAP once and ASPC on successive frames")
    args = parser.parse_args()
    for method in (None, 7):
        for unpaired in (0, 2):
            with tempfile.TemporaryDirectory() as tmp:
                check(Path(tmp), unpaired, method, args.local, args.sap, args.atomic)
