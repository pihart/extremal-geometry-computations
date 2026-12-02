"""Rebuild the signed shell-count row from the rank-26 packing proof."""
import json
import sys
from fractions import Fraction as F
from math import comb
from pathlib import Path

from flint import fmpq, fmpq_poly

def count_row(directory):
    sys.path.insert(0, str(directory))
    from independent_master import verify
    from independent_compact import compact_data

    proof = directory / 'cross28to26a-r0-rigorous3.json'
    record = json.loads(proof.read_bytes())
    state = verify(proof, details=True, portable=True)
    data = json.loads((directory / record['height_file']).read_bytes())
    edges = list(map(F, data['grid']))
    assert edges[0] == 1 and edges[-1] < 4
    _, terms, _ = compact_data(state['c'])
    values = []
    for left, right, height in zip(edges, edges[1:], data['heights']):
        polynomial = sum((-2*(2**26-1)*g for end,g in terms if fmpq(str(right))<=end),
                         fmpq_poly([0]))
        local = polynomial(fmpq_poly([fmpq(str(left)),fmpq(str(right-left))]))
        degree = max(0,local.degree())
        # Bernstein coefficients bound the compact correction on this whole bin.
        lower = min(sum(local[j]*fmpq(comb(i,j),comb(degree,j)) for j in range(i+1))
                    for i in range(degree+1))
        values.append(F(height,data['unit']) + F(str(lower)))
    cost = F(record['rho'])*F(record['q0']) - F(record['p0'])
    return list(map(str, edges)), list(map(str, values)), str(cost)

if __name__ == '__main__':
    print(json.dumps(count_row(Path(sys.argv[1]).resolve())))
