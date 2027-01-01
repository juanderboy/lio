"""Export neutral spherical atomic HF orbitals for LIO's experimental guesses."""
import argparse
from pathlib import Path
import struct

import numpy as np
from pyscf import gto
from pyscf.data.elements import ELEMENTS
from pyscf.scf import atom_hf

from def2_basis import block


def export(basis, output):
    source = basis.read_bytes()
    records = bytearray(b'LIOATOM1' + struct.pack('=i', len(source)) + source)
    chunks = source.decode('ascii').split('gaussian\n')
    if chunks[0] or len(chunks) < 2 or not chunks[-1].endswith('endbasis\n'):
        raise ValueError('Expected a combined file from def2_basis.py')
    chunks[-1] = chunks[-1][:-len('endbasis\n')]
    seen = set()
    for chunk in chunks[1:]:
        z = int(chunk.split()[0])
        if z in seen or not 1 <= z <= 36:
            raise ValueError('Expected unique elements H through Kr')
        seen.add(z)
        name = next((b for b in ('def2-svp', 'def2-tzvp')
                     if chunk == block(z, b) + block(z, 'def2-universal-jfit')), None)
        if not name:
            raise ValueError(f'Unsupported basis block for Z={z}')
        symbol = ELEMENTS[z]
        mol = gto.M(atom=f'{symbol} 0 0 0', spin=z % 2, basis=name, verbose=0)
        _, energies, coeff, occ = atom_hf.get_atm_nrhf(mol)[symbol]
        keep = occ > 0
        c = coeff[:, keep]
        if abs(occ.sum()-z) > 1e-7 or not np.allclose(
                c.T @ mol.intor_symmetric('int1e_ovlp') @ c, np.eye(c.shape[1]), atol=1e-8):
            raise ValueError(f'Invalid atomic orbitals for {symbol}')
        records.extend(struct.pack('=3i', z, *c.shape))
        for arr in (energies[keep], occ[keep], c):
            records.extend(np.asarray(arr, dtype='=f8').tobytes(order='F'))
    records.extend(struct.pack('=3i', 0, 0, 0))
    with output.open('xb') as f:
        f.write(records)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('basis', type=Path)
    parser.add_argument('-o', '--output', required=True, type=Path)
    args = parser.parse_args()
    export(args.basis, args.output)
