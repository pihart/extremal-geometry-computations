"""Exact Farey and rounding checks for the two Hermite improvements in Table 2."""

from fractions import Fraction
from math import isqrt


def verify(rank, determinant, saving):
    # x = rank * determinant**(2/rank) / 8 is irrational in both ranks.
    m = rank * (rank + 1) // 2
    b = isqrt(16**m // (2**(m - rank) * determinant**(rank + 1)))
    denominator_limit = b**2
    x_power = Fraction(rank**rank * determinant**2, 8**rank)

    # Adjacent Farey fractions enclosing x, starting with 0 and infinity.
    p, q, r, s = 0, 1, 1, 0
    while q + s <= denominator_limit:
        middle = Fraction(p + r, q + s)
        if middle**rank < x_power:
            p, q = p + r, q + s
        else:
            r, s = p + r, q + s
    assert r*q - p*s == 1 and max(q, s) <= denominator_limit < q + s
    assert Fraction(p, q)**rank < x_power < Fraction(r, s)**rank

    upper_squared = Fraction(2 * rank * s, r)
    scale = 10**65
    upper = Fraction(isqrt(int(upper_squared * scale**2)) + 1, scale)
    assert upper**2 > upper_squared
    assert (upper + saving)**rank * determinant < 4**rank
    print(f"Rank {rank}: squared dual minimum product <= {upper_squared}")


if __name__ == "__main__":
    verify(10, 768, Fraction(8, 10**44))
    verify(11, 972, Fraction(1, 10**54))
