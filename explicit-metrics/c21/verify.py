"""Verify the shell data for strict local optimality of the charge-21 boost."""

from fractions import Fraction
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import subprocess
import sys

import numpy as np


ORIENT = Path(__file__).resolve().parents[1] / "orient"
sys.path.insert(0, str(ORIENT))
from verify import enumerate_dual


def full_rank_mod(rows, dimension, prime=65521):
    """Return the rank, stopping once enough independent rows are found."""
    basis = {}
    for row in rows:
        v = row % prime
        for pivot, entry in sorted(basis.items()):
            v = (v - v[pivot] * entry) % prime
        nonzero = np.flatnonzero(v)
        if len(nonzero):
            pivot = int(nonzero[0])
            basis[pivot] = v * pow(int(v[pivot]), -1, prime) % prime
            if len(basis) == dimension:
                break
    return len(basis)


def main():
    gram = json.loads((ORIENT / "grams.json").read_text())["21"]
    G = np.array(gram, dtype=np.int64)
    assert np.array_equal(G, G.T) and (np.diag(G) % 2 == 0).all()
    torsion = np.array([int(i in (1, 2, 3, 6, 7, 8, 9, 12, 14, 16, 18, 19, 21))
                        for i in range(1, 22)], dtype=np.int64)
    assert full_rank_mod(G, 21, prime=2) == 20
    assert (G @ torsion % 2 == 0).all() and int(torsion @ G @ torsion) == 60
    with TemporaryDirectory() as temp:
        exe = Path(temp) / "enumerate"
        subprocess.run(["cc", "-O3", "-std=c11", ORIENT / "enumerate.c", "-o", exe], check=True)
        covectors, denominator, numerator = enumerate_dual(gram, Fraction(4), exe)

    assert denominator == 12
    assert np.array_equal(numerator @ G, denominator * np.eye(21, dtype=np.int64))
    assert np.abs(covectors).max() <= 4 and np.abs(numerator).max() <= 10**7
    coordinates = covectors @ numerator
    squared = (covectors * coordinates).sum(axis=1)
    assert squared.min() == 27

    in_primal = (coordinates % denominator == 0).all(axis=1)
    pure = covectors[in_primal]
    assert len(pure) == 26082 and (squared[in_primal] == 48).all()
    assert np.array_equal(pure.T @ pure, 4968 * G)
    i, j = np.triu_indices(21)
    symmetric_rank = full_rank_mod((v[i] * v[j] for v in pure), len(i))
    assert symmetric_rank == 231

    anti = covectors[(squared == 36) & ((2 * coordinates) % denominator == 0).all(axis=1)]
    assert len(anti) == 1680 and np.array_equal(anti.T @ anti, 240 * G)

    groups = {}
    for v, coordinate in zip(covectors[squared == 27], coordinates[squared == 27]):
        groups.setdefault(tuple(coordinate % denominator), []).append((v, coordinate))
    i, j = np.triu_indices(21, k=1)
    wedges = [
        v[i] * w[j] - v[j] * w[i]
        for group in groups.values()
        for (v, coordinate), (w, _) in combinations(group, 2)
        if int(coordinate @ w) == -9
    ]
    assert len(wedges) == 3360
    skew_rank = full_rank_mod(wedges, len(i))
    assert skew_rank == 210
    print(f"Dual vectors through squared norm four: {len(covectors)}; dual minimum: 9/4")
    print(f"Pure covectors per side: {len(pure)}; second moment: 4968G; symmetric rank: {symmetric_rank}")
    print(f"Anti-diagonal covectors: {len(anti)}; second moment: 240G")
    print(f"Unordered mixed pairs: {len(wedges)}; skew rank: {skew_rank}")


if __name__ == "__main__":
    main()
