"""Exact spectral certificates. Run with Python 3, NumPy, and SymPy."""
import itertools
import json
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np
import sympy as sp


ROOT = Path(__file__).resolve().parent


def ball(gram, bound):
    """Integer points in a closed rational ellipsoid by integer LDL recursion."""
    size = gram.rows
    lower, diagonal = gram.LDLdecomposition()
    rows = []
    weights = []
    for i in range(size):
        tail = list(lower[i:, i])
        den = math.lcm(*(int(u.q) for u in tail))
        rows.append([int(u * den) for u in tail])
        weights.append(Fraction(diagonal[i, i]) / den**2)
    scale = math.lcm(Fraction(bound).denominator, *(u.denominator for u in weights))
    weights = [int(w * scale) for w in weights]
    z = [0] * size

    def walk(i, remaining):
        if i < 0:
            yield tuple(z)
            return
        a, *tail = rows[i]
        shift = sum(x*y for x, y in zip(tail, z[i+1:]))
        radius = math.isqrt(remaining // weights[i])
        for k in range(-((radius + shift) // a), (radius - shift) // a + 1):
            z[i] = k
            yield from walk(i-1, remaining - weights[i] * (a*k+shift)**2)

    yield from walk(size-1, int(scale * bound))


def verify():
    c = 17
    name = "L17d"
    G = sp.Matrix(json.loads((ROOT / (name + ".json")).read_text()))
    assert G == G.T and G.is_positive_definite and all(g % 2 == 0 for g in G.diagonal())
    H = G.inv()
    assert not any(any(z) for z in ball(G, 3)) and min(G.diagonal()) == 4

    desc = json.loads((ROOT / f"metric{c}.json").read_text())
    K = sp.zeros(c)
    for (i, j), val in zip(itertools.combinations(range(c), 2), desc["upper"], strict=True):
        K[i, j] = sp.Rational(val, desc["scale"])
        K[j, i] = -K[i, j]
    Q = desc["sign"] * (H-K).inv() * (H+K)
    assert Q.T * H * Q == H
    r = Fraction(*desc["r"])
    C, S = (r + 1/r)/2, (r - 1/r)/2
    t = Fraction(3, 2)
    cut = Fraction(21, 8)

    # Integer matrix for discriminant labels. The numerator extractions below
    # explicitly create arbitrary-precision Python integers.
    den = math.lcm(*(int(u.q) for u in H))
    gram_num = [[int(den*u) for u in row] for row in H.tolist()]
    groups = defaultdict(list)
    minimum = cut
    for v in ball(H, cut):
        if not any(v):
            continue
        Hv = tuple(sum(a*b for a,b in zip(row, v)) for row in gram_num)
        n = sum(a*b for a,b in zip(v, Hv))
        minimum = min(minimum, Fraction(n, den))
        if n < cut*den:
            groups[(n, tuple(a % den for a in Hv))].append(v)
    assert minimum == t

    cross = sp.Rational(S.numerator, S.denominator) * H * Q
    unit = math.lcm(den*C.denominator, *(int(u.q) for u in cross))
    B = np.array([[int(u*unit) for u in row] for row in cross.tolist()], dtype=object)
    assert B.dtype == object
    best = None
    multiplicity = 0
    witness = None
    pairs = 0
    for (n, _label), vectors in groups.items():
        X = np.array(vectors, dtype=object)
        Y = np.array([u for u in vectors if next(a for a in u if a) > 0], dtype=object)
        if not len(Y):
            continue
        baseline = n * C * unit / den
        assert baseline.denominator == 1
        values = Y @ B @ X.T + int(baseline)
        pairs += values.size
        i, j = np.unravel_index(values.argmin(), values.shape)
        score = int(values[i, j])
        if best is None or score < best:
            best = score
            multiplicity = 0
            witness = [Y[i].tolist(), X[j].tolist()]
        if score == best:
            multiplicity += int(np.count_nonzero(values == score))
    gap = Fraction(best, unit)
    assert t < gap < min(2*C, cut/r)
    delta = t + 1 - C*gap
    assert delta > 0 and delta**2 > S**2 * (gap**2 - 1)
    assert gap > Fraction(16524, 10000) and multiplicity == 1
    return dict(charge=c, pure_lower=str(2*C), null_tail_lower=str(cut/r),
                enumerated_pairs=pairs, shortest_pairs=multiplicity, gap=str(gap), decimal=float(gap),
                witness=witness)


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
