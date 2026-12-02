"""Enclose benchmark cutoffs C=2πd by exact rational comparisons."""
from math import factorial, prod
from fractions import Fraction as Q


def atan_partial(q, count):
    return sum((-1)**i * q**(2*i+1)/(2*i+1) for i in range(count))


# Machin's identity π/4 = 4 atan(1/5) - atan(1/239).
pi_lo = 16*atan_partial(Q(1,5),12)-4*atan_partial(Q(1,239),5)
pi_hi = 16*atan_partial(Q(1,5),13)-4*atan_partial(Q(1,239),4)
assert Q('3.14159265358979') < pi_lo < pi_hi < Q('3.14159265358980')
# If Δ ≤ T, the induced bound on C is 8*(T*Γ(n/2+1))^(2/n).
for n, density, left, right in [
    (9, '.184380634', '13.239871', '13.239872'),
    (13, '.0488231948', '16.023051', '16.023052'),
    (15, '.0256118267', '17.532395', '17.532396'),
    (16, '.0187461206', '18.318671', '18.318672'),
    (17, '.0138839313', '19.134214', '19.134215'),
    (18, '.0103704834', '19.969843', '19.969844'),
]:
    if n%2:
        ratio = Q(prod(range(1,n+1,2)),2**((n+1)//2))
        lo, hi = ratio**2*pi_lo, ratio**2*pi_hi
    else:
        lo = hi = factorial(n//2)**2
    assert (Q(left)/8)**n < Q(density)**2*lo <= Q(density)**2*hi < (Q(right)/8)**n
    print(n, left, '< packing-derived cutoff <', right)
# Mordell in rank 13 with γ12=4/√3. Raise to power 11.
assert Q('15.657579')**11 < (2*pi_lo)**11*Q(16,3)**6
assert (2*pi_hi)**11*Q(16,3)**6 < Q('15.657580')**11
# Both initial rank-nine targets improve the exact Proposition 7.14 cutoff.
assert Q('12.566')**18*(1+Q(1,84**9)) < (4*pi_lo)**18
assert 4*pi_hi < Q('13.20')
