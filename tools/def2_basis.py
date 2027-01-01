"""Export all-electron def2 orbital and Coulomb-fitting blocks for LIO."""
import argparse
from pathlib import Path

from pyscf import gto
from pyscf.data.elements import ELEMENTS


def block(z, name):
    columns = []
    for l, *rows in gto.basis.load(name, ELEMENTS[z]):
        alpha, *coeff = zip(*rows)
        for c in coeff:
            columns.append((l, list(zip(alpha, c))))
    lines = [f"{z} {sum(len(c) for _, c in columns)} {len(columns)}",
             " ".join(str(len(c)) for _, c in columns),
             " ".join(str(l) for l, _ in columns)]
    lines.extend(f"{a:.17g} {c:.17g}" for _, col in columns for a, c in col)
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("elements", nargs="+", help="Element symbols, e.g. H C N O S Fe")
    parser.add_argument("--basis", choices=["def2-svp", "def2-tzvp"], default="def2-svp")
    parser.add_argument("--tzvp", nargs="+", default=[], help="Override selected elements with def2-TZVP")
    parser.add_argument("-o", "--output", required=True, type=Path)
    args = parser.parse_args()

    def numbers(symbols):
        result = set()
        for symbol in symbols:
            if symbol.capitalize() not in ELEMENTS[1:37]:
                parser.error(f"Expected an all-electron element from H to Kr, got {symbol}")
            result.add(ELEMENTS.index(symbol.capitalize()))
        return result

    elements = numbers(args.elements)
    overrides = numbers(args.tzvp)
    if not overrides <= elements:
        parser.error("Each --tzvp element must also appear in the element list")
    blocks = []
    for z in sorted(elements):
        name = "def2-tzvp" if z in overrides else args.basis
        blocks.append("gaussian\n"+block(z,name)+block(z,"def2-universal-jfit"))
        print(ELEMENTS[z], name, "def2-universal-jfit")
    with args.output.open("x") as out:
        out.write("".join(blocks)+"endbasis\n")


if __name__ == "__main__":
    main()
