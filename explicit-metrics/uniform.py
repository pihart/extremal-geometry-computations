"""Verify the 2-torsion step and equality witnesses for the uniform boost."""
from itertools import product
from pathlib import Path
import json

GRAMS = json.loads((Path(__file__).resolve().parent / "orient/grams.json").read_text())
WITNESS_21 = [-5,1,-1,0,2,1,3,-3,-3,-6,-4,-3,-2,-1,0,-1,0,-1,1,0,-1]


def multiply(gram, vector):
    return [sum(a*b for a,b in zip(row, vector)) for row in gram]


def norm(gram, vector):
    return sum(a*b for a,b in zip(vector, multiply(gram, vector)))


def binary_kernel(gram):
    pivots = {}
    relations = []
    for i, row in enumerate(gram):
        bits = sum((a % 2) << j for j,a in enumerate(row))
        coeff = 1 << i
        while bits and bits.bit_length() in pivots:
            b, c = pivots[bits.bit_length()]
            bits ^= b
            coeff ^= c
        if bits:
            pivots[bits.bit_length()] = bits, coeff
        else:
            relations.append(coeff)
    for indices in product([False,True], repeat=len(relations)):
        z = 0
        for use, relation in zip(indices, relations):
            if use:
                z ^= relation
        yield [(z >> j) & 1 for j in range(len(gram))]


if __name__ == "__main__":
    for charge in (21,22,23):
        gram = GRAMS[str(charge)]
        assert gram[0][0] == 4
        kernel = list(binary_kernel(gram))
        assert len(kernel) == {21:2,22:4,23:2}[charge]
        for v in kernel:
            assert all(a%2 == 0 for a in multiply(gram, v))
            assert norm(gram,v)%8 == (4 if any(v) else 0)
        w = WITNESS_21 if charge==21 else [int(i in (2,3,4,8,12)) for i in range(1,charge+1)]
        assert norm(gram,w) == 12 and all(a%2 == 0 for a in multiply(gram,w))
        print(f"c={charge}: {len(kernel)-1} nonzero 2-torsion classes, all of norm 1 mod 2; norm-3 witness verified")
