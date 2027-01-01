"""Check deterministic spherical XC accumulation and profile labels."""
import csv
import os
import re
from pathlib import Path
import subprocess
import tempfile


def run(root, workers, blas=1, profile=True, threads=4):
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), LIO_SPHERICAL_TRACE="1", OMP_DYNAMIC="FALSE",
               OPENBLAS_NUM_THREADS=str(blas), LIO_SCF_PROFILE=str(int(profile)))
    env.pop("LIO_XC_TILE_THREADS", None)
    if workers is not None:
        env["LIO_XC_TILE_THREADS"] = str(workers)
    exe = Path(env["LIOHOME"]) / "liosolo/liosolo"
    result = subprocess.run([exe, "-i", "lio.in", "-c", "geom.xyz"], cwd=root,
                            env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if workers == 0 or (workers and workers > 1 and blas > 1):
        assert result.returncode and ("LIO_XC_TILE_THREADS" if not workers else
                                      "OPENBLAS_NUM_THREADS") in result.stdout, result.stdout
        return
    assert result.returncode == 0 and "Spherical PBE energy" in result.stdout, result.stdout
    assert "1.00E-06 in Rho mean squared difference,  1.00E-06 Eh in energy differences." in result.stdout
    # Compare every trace field except elapsed seconds.
    steps = [fields[:-2] + fields[-1:] for line in result.stdout.splitlines()
             if (fields := line.split()) and fields[0] == "SPH_SCF" and fields[1].isdigit()]
    assert steps
    if profile:
        with (root / "scf_profile.tsv").open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        cache = [int(row["array_bytes"]) for row in rows if row["stage"] == "xc_cache"]
        assert len(cache) == 1 and 0 <= cache[0] <= 96 * 1024**2
        count = int(re.search(r"XC tile workers requested: (\d+)", result.stdout)[1])
        if workers is not None:
            assert count == min(workers, threads)
        elif threads == 1 or blas > 1:
            assert count == 1
        else:
            assert count in (1, min(4, threads))
        key = "xc.worker." if count > 1 else "xc."
        for stage in ["xc_total", key+"density", key+"fock"]:
            assert sum(row["stage"] == stage for row in rows) == len(steps)
    numerical = steps, next(line for line in result.stdout.splitlines() if "Spherical PBE energy" in line)
    return numerical, count if profile else None


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        (root / "geom.xyz").write_text("8 0 0 0\n1 0 -.757 .587\n1 0 .757 .587\n")
        (root / "lio.in").write_text(
            "&lio spherical=t,shell_local=t,natom=3,int_basis=t,basis_set='DZVP',"
            "igrid=3,igrid2=3,conver_method=2,ndiis=15,told=1.d-6,etold=1.d-6,writeforces=f /\n")
        ref, selected = run(root, None)
        assert run(root, 1)[0] == ref
        run(root, None, blas=2)
        assert run(root, None, threads=1)[1] == 1
        assert run(root, None, threads=2)[1] == min(2, selected)
        run(root, 0)
        run(root, 4, blas=2)
        if selected == 1:
            print("Serial fallback passed. Parallel test skipped: check the OpenBLAS threading model.")
        else:
            for count in (2, 4):
                assert run(root, count)[0] == ref
            assert run(root, 4, profile=False)[0] == ref
            print("Serial and parallel XC agree for all water SCF cycles.")
