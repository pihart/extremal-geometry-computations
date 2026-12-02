"""Rational block estimates for the rank-nine Lambda and S reference domains."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, floor, isqrt


@lru_cache(maxsize=8192)
def log_bounds(x):
    """Outward bounds using the atanh expansion of log(x), x >= 1."""
    assert x >= 1
    y = (x - 1) / (x + 1)
    power = y
    total = F(0)
    for k in range(20):
        total += 2 * power / (2*k + 1)
        power *= y*y
    error = 2 * power / (41 * (1-y*y))
    unit = 10**10
    return F(floor(unit * total), unit), F(ceil(unit * (total + error)), unit)


@lru_cache(maxsize=8192)
def trace_parameter(L):
    """Choose a so that x <= a log x + (a-1)/x + 2-a for 0<x<=L."""
    if L <= 1:
        return F(2)
    lower, _ = log_bounds(L)
    coefficient = lower + 1/L - 1
    assert coefficient > 0
    needed = (L + 1/L - 2) / coefficient
    a = max(F(2), F(ceil(512 * needed),512))
    assert a * lower + (a-1)/L + 2-a >= L
    return a


def verify_lambda(g=F(46,25)):
    # A hypothetical violation implies det Y < T, 1/T < q < 2/g^2.
    T = (4/g)**9 / 512
    low, high = 1/T, 2/g**2
    if low >= high:
        return 0, F(0)
    cells = 0
    largest = F(0)
    stack = [(low, high, F(0), 9*high-1, 0)]
    while stack:
        q0,q1,r0,r1,depth = stack.pop()
        U = 9 - (1+r0)/q1
        beta = q0/T
        if U <= 0 or (U/8)**8 < beta:
            continue
        # det(A^-1) >= beta. If its least eigenvalue is <= 1/L,
        # its determinant is <= (1/L) ((U-1/L)/7)^7.
        def excludes(j):
            alpha = F(256,j)
            return 8*alpha <= U and alpha*((U-alpha)/7)**7 < beta
        last = 256
        while not excludes(last):
            last *= 2
        first = 1
        while first < last:
            middle = (first+last)//2
            if excludes(middle):
                last = middle
            else:
                first = middle+1
        assert excludes(first)
        L = F(first,256)
        a = trace_parameter(L)
        _, upper = log_bounds(T/q0)
        trA = a*upper + (a-1)*U + 8*(2-a)
        unit = 10**5
        sqrt_low = F(isqrt(floor(unit**2*r1)),unit)
        # max(0,8r-2sqrt(r)) is nondecreasing for r>=0.
        bound = trA + 8*q1 + L*max(0,8*r1-2*sqrt_low)
        if bound < 16:
            cells += 1
            largest = max(largest,bound)
            continue
        if depth >= 36:
            raise ValueError(f'unresolved q,r rectangle {q0,q1,r0,r1}')
        if q1-q0 > r1-r0:
            mid = (q0+q1)/2
            stack.extend([(q0,mid,r0,r1,depth+1),(mid,q1,r0,r1,depth+1)])
        else:
            mid = (r0+r1)/2
            stack.extend([(q0,q1,r0,mid,depth+1),(q0,q1,mid,r1,depth+1)])
    return cells, largest


def verify_elementary():
    # Hand proofs for both forms at the initially proposed target 15/8.
    g = F(15,8)
    for name, Dscale, schur, invscale, T, q0, q1, rmax in (
        ('Lambda', F(1,512), F(1), F(2), F(1788,1000), F(559,1000),
         F(57,100), F(19,100)),
        ('S', F(9,5120), F(81,100), F(20,9), F(1609,1000), F(503,1000),
         F(512,1000), F(68,1000))):
        assert Dscale*(4/g)**9 < T and schur/T > q0
        assert 4/(g*g*invscale) <= q1
        U = 9-1/q1
        assert F(8,3) <= U and F(1,3)*((U-F(1,3))/7)**7 < q0/T
        assert (9-(1+rmax)/q1)**8 < 8**8*q0/T
        assert log_bounds(T/q0)[1] < F(117,100)
        base = 11 + 4*F(117,100) - 3/q1
        if name == 'Lambda':
            assert F(43,100)**2 <= rmax
            end = -3*rmax/q1 + 3*(8*rmax - 2*F(43,100))
            assert base + 8*q1 + max(0,end) < 16
        else:
            assert base + 10*q1 + (30-3/q1)*rmax < 18


if __name__ == '__main__':
    verify_elementary()
    print('Both elementary 15/8 comparisons passed.')
    cells, largest = verify_lambda()
    print(f'Lambda passes at 46/25 in {cells} contact tests. '
          f'Largest right-hand side <= {ceil(largest*10**6)}/1000000 < 16.')
