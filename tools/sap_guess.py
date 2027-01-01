"""Export PySCF SAP Gaussian screening charges for spherical LIO."""
import argparse
from pathlib import Path

from pyscf import gto
from pyscf.data.elements import ELEMENTS


def export(elements, output):
    rows = []
    for z in sorted({ELEMENTS.index(e.capitalize()) for e in elements}):
        if not 1 <= z <= 54:
            raise ValueError("Expected elements H through Xe")
        shell, = gto.basis.load("sapgrasplarge", ELEMENTS[z])
        if shell[0] != 0 or abs(sum(c for a, c in shell[1:]) + z) > 1e-6:
            raise ValueError(f"Invalid SAP expansion for {ELEMENTS[z]}")
        rows.append(f"{z} {len(shell)-1}")
        rows.extend(f"{a:.17g} {-c:.17g}" for a, c in shell[1:])
    if not rows:
        raise ValueError("Missing elements")
    with Path(output).open("x") as out:
        out.write("\n".join(rows) + "\n0 0\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("elements", nargs="+")
    parser.add_argument("-o", "--output", required=True)
    args = parser.parse_args()
    try:
        export(args.elements, args.output)
    except (ValueError, FileExistsError) as exc:
        parser.error(str(exc))
