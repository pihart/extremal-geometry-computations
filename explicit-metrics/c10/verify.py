"""Exact root and half-vector estimates for the doubled charge-five lattice."""
from fractions import Fraction
from itertools import combinations, product

column = (2192, 10752, -868, -4963, 6692)
denominator = 13805
for shift in range(5):
    dot = sum(column[i] * column[(i - shift) % 5] for i in range(5))
    assert dot == (denominator**2 if shift == 0 else 0)

roots = [(i, j, s) for i, j in combinations(range(10), 2) for s in (-1, 1)]
# One representative e_i + s e_j from each antipodal pair.
def pairing_coefficients(left, right):
    i, j, s = left
    k, l, t = right
    coeff = [0] * 5
    for x, y, sign in [(i, k, 1), (i, l, t), (j, k, s), (j, l, s*t)]:
        if x // 5 == y // 5:
            coeff[(x-y) % 5] += sign
    return tuple(coeff)

coefficients = {pairing_coefficients(v, w) for v, w in product(roots, repeat=2)}
extrema = set()
maximum = 0
for coeff in coefficients:
    value = sum(x*y for x, y in zip(coeff, column))
    if abs(value) > maximum:
        extrema.clear()
        maximum = abs(value)
    if abs(value) == maximum:
        extrema.add(tuple(x if value >= 0 else -x for x in coeff))

assert extrema == {(0, 1, -1, -1, 1)}
rho = Fraction(maximum, denominator)
assert rho == Fraction(4655, 2761)
assert rho > Fraction(5, 3) and 4 * rho**2 > 8
assert Fraction(sum(map(abs, column)), denominator) < 5 * rho / 4
# Derivative of the first column under the infinitesimal cyclic rotation.
derivative = [column[(i-1) % 5] - column[(i+1) % 5] for i in range(5)]
assert sum(x*y for x, y in zip(extrema.pop(), derivative)) == -12250
assert rho**2 / (rho**2-1) == Fraction(4655**2, 14045904)
print("Verified orthogonality, root-pair maximum and derivative, and shell bounds.")
