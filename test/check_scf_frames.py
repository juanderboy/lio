"""SCF budgets and spherical ASPC across successive XYZ frames (CPU double)."""
import os
from pathlib import Path
import re
import subprocess
import tempfile

from check_shell_pbe import AUX, ORBITAL, block
from test_pbe_gradient import WATER

solo = Path(os.environ["LIOHOME"]) / "liosolo/liosolo"


def run(folder, xyz, options, spherical=True, fail=False):
    (folder / "geom.xyz").write_text(xyz)
    (folder / "lio.in").write_text(f"&lio igrid=3,igrid2=3,told=1.d-6,etold=1.d-6,{options} /\n&lionml ndyn_steps=0,edyn_steps=0 /\n")
    args = ["-spherical", "-b", "basis"] if spherical else ["-v"]
    proc = subprocess.run([solo, "-i", "lio.in", "-c", "geom.xyz", *args],
                          cwd=folder, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if bool(proc.returncode) != fail:
        raise RuntimeError(proc.stdout[-1500:])
    return proc.stdout


def steps(out):
    return len(re.findall(r"^\s*Step =\s*\d+\s*\|", out, re.M))


def energies(out):
    return [float(x) for x in re.findall(r"Spherical PBE energy \(Eh\)\s+(\S+)", out)]


def limits(folder):
    for spherical in (False, True):
        opts = 'natom=3,open=.false.,nunp=0,charge=0'
        if not spherical:
            opts += ',gpu_level=4,int_basis=t,basis_set="TZVP"'
        n = steps(run(folder, WATER, opts, spherical))
        assert n > 3
        for limit in (n-1, n, n+1):
            out = run(folder, WATER, f"{opts},nmax={limit}", spherical, spherical and limit<n)
            ok = bool(energies(out)) if spherical else "Convergence achieved" in out
            assert steps(out) == min(n, limit) and ok == (limit >= n), out[-1200:]
            assert "SCF #1" in out and "dE (Eh)" in out and "Time (s)" in out
            assert ("SCF converged (" if ok else "SCF not converged (cycle limit:") in out
            assert re.search(r"Step = +1 +[|] +[-0-9.]+ +-- ", out)
            if not ok:
                assert ("spherical SCF did not converge" if spherical else "No convergence achieved") in out
        print("spherical" if spherical else "Cartesian", "limit checks passed", n, flush=True)
        if not spherical:
            out = run(folder, WATER, f"{opts},nmax={n-1},rho_ls=1", False)
            assert n <= steps(out) <= 2*(n-1)
            assert "Convergence achieved" in out or (steps(out) == 2*(n-1) and "No convergence achieved" in out)


def frames(folder, spin):
    n = 2 if spin else 3
    opts = f"natom={n},open={'.true.' if spin else '.false.'},nunp={spin}"
    xyz = [f"{n}\nframe {i}\n" + (f"8 0 0 0\n8 0 0 {1.21+i*.001}\n" if spin else
           f"8 0 0 0\n1 0 -.757 .587\n1 0 .757 {.587+i*.001}\n") for i in range(6)]
    independent = [run(folder, frame, opts) for frame in xyz]
    out = run(folder, "".join(xyz), opts+",shell_frames=6")
    values = energies(out)
    assert len(values) == len(xyz)
    delta = max(abs(a-energies(b)[0]) for a,b in zip(values, independent))
    counts = [steps(x) for x in out.split("Spherical frame ")[1:]]
    print("spin", spin, "max delta", delta, "cold", list(map(steps, independent)), "ASPC", counts, flush=True)
    assert delta < 1e-6 and sum(counts) < sum(map(steps, independent))
    # A,A,B,C,D,E,E,F checks repetition at startup and after ring wrap.
    sequence = [0, 0, 1, 2, 3, 4, 4, 5]
    repeated = run(folder, "".join(xyz[i] for i in sequence), opts+",shell_frames=8")
    assert repeated.count("Spherical cold start initial_guess=3") == 1
    assert re.findall(r"ASPC order=(\d+)", repeated) == list("1123414")
    assert repeated.count("(repeated QM geometry)") == 2
    assert max(abs(a-values[i]) for a,i in zip(energies(repeated), sequence, strict=True)) < 1e-6
    print("repeated", spin, [steps(x) for x in repeated.split("Spherical frame ")[1:]], flush=True)
    failed = folder / f"failed{spin}"
    run(folder, xyz[0], opts+f',nmax=2,shell_save="{failed.name}"', fail=True)
    assert not failed.exists()
    path = folder / f"guess{spin}"
    run(folder, xyz[0], opts+f',shell_save="{path.name}"')
    resume = opts+f',shell_restart="{path.name}"'
    restarted = run(folder, xyz[1], resume)
    assert abs(energies(restarted)[0]-values[1]) < 1e-8
    assert steps(restarted) == counts[1]
    print("restart", spin, steps(restarted), flush=True)
    changed = resume.replace("nunp=2", "nunp=0") if spin else resume.replace(".false.", ".true.")
    assert "incompatible spherical checkpoint" in run(folder, xyz[1], changed, fail=True)
    basis = folder / "basis"
    original = basis.read_text()
    basis.write_text(original+"\n")
    assert "incompatible spherical checkpoint" in run(folder, xyz[1], resume, fail=True)
    # A case change may be rejected by the basis reader itself. Instead
    # change a byte in the saved basis without changing its length.
    basis.write_text(original)
    data = path.read_bytes()
    path.write_bytes(data.replace(b"gaussian", b"GAUSSIAN", 1))
    assert "basis changed" in run(folder, xyz[1], resume, fail=True)
    path.write_bytes(data)
    path.write_bytes(path.read_bytes()[:-8])
    assert "truncated spherical checkpoint" in run(folder, xyz[1], resume, fail=True)
    bad = run(folder, xyz[0]+xyz[1].replace("8 0", "7 0", 1), opts+",shell_frames=2", fail=True)
    assert "atom order changed" in bad and len(energies(bad)) == 1


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        (folder / "basis").write_text("".join("gaussian\n"+block(i, ORBITAL)+block(i, AUX)
                                              for i in (1,8))+"endbasis\n")
        limits(folder)
        frames(folder, 0)
        frames(folder, 2)
