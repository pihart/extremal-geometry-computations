"""Exact rational matrix operations and ellipsoid enumeration."""
from fractions import Fraction as F
from math import isqrt, lcm


def transpose(A):
    return list(zip(*A))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def multiply(A, B):
    return [[dot(x, y) for y in transpose(B)] for x in A]


def inverse(A):
    n = len(A)
    M = [[F(v) for v in row]+[F(i == j) for j in range(n)] for i, row in enumerate(A)]
    for i in range(n):
        M[i] = [v/M[i][i] for v in M[i]]
        for j in range(n):
            if j != i:
                M[j] = [v-M[j][i]*w for v,w in zip(M[j], M[i])]
    return [row[n:] for row in M]


def enumerate_shells(A, cap):
    # A = U^T diag(d) U with U unit upper triangular.
    n = len(A)
    U = [[F(i == j) for j in range(n)] for i in range(n)]
    d = []
    for i in range(n):
        d.append(F(A[i][i])-sum(d[k]*U[k][i]**2 for k in range(i)))
        for j in range(i+1,n):
            U[i][j] = (A[i][j]-sum(d[k]*U[k][i]*U[k][j] for k in range(i)))/d[i]
    q = [lcm(*(v.denominator for v in row)) for row in U]
    rows = [[int(v*q[i]) for v in row] for i,row in enumerate(U)]
    factors = [d[i]/q[i]**2 for i in range(n)]
    scale = lcm(F(cap).denominator, *(v.denominator for v in factors))
    weights = [int(v*scale) for v in factors]
    limit = int(cap*scale)
    x = [0]*n

    def walk(i, available):
        if i < 0:
            yield F(limit-available,scale), tuple(x)
            return
        h = dot(rows[i][i+1:], x[i+1:])
        radius = isqrt(available//weights[i])
        for k in range(-((h+radius)//q[i]), (radius-h)//q[i]+1):
            x[i] = k
            yield from walk(i-1, available-weights[i]*(k*q[i]+h)**2)
    yield from walk(n-1, limit)
