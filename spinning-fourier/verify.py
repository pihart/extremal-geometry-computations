"""Exact Bernstein verification of a spinning Fourier witness (stdlib)."""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, lcm
from pathlib import Path
import json


def pi_bounds():
    # Machin's identity and alternating-series remainders.
    def atan(q):
        lower = sum(Q((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(16))
        return lower, lower + Q(1, 33*q**33)
    a, b = atan(5)
    c, d = atan(239)
    lo, hi = Q(3141592653589793, 10**15), Q(3141592653589794, 10**15)
    if not lo < 16*a-4*d <= 16*b-4*c < hi:
        raise ValueError('invalid pi enclosure')
    return lo, hi


@lru_cache(None)
def interpolation(n):
    """Inverse of the Bernstein evaluation matrix at the nodes j/n."""
    if n == 0:
        return [[Q(1)]]
    a = [[Q(comb(n,k)*j**k*(n-j)**(n-k)) for k in range(n+1)]
         + [Q(int(k==j)*n**n) for k in range(n+1)] for j in range(n+1)]
    for k in range(n+1):
        pivot = next(j for j in range(k,n+1) if a[j][k])
        a[k], a[pivot] = a[pivot], a[k]
        pivot_value = a[k][k]
        a[k] = [v/pivot_value for v in a[k]]
        for j in range(n+1):
            if j != k and a[j][k]:
                factor = a[j][k]
                a[j] = [v-factor*w for v,w in zip(a[j],a[k])]
    return [r[n+1:] for r in a]


def grid(lo, hi, degree):
    if not degree:
        return [lo]
    return [lo + (hi-lo)*i/degree for i in range(degree+1)]


def transform(columns, n):
    matrix = interpolation(n)
    return [[sum(w*v for w,v in zip(row,col) if w) for row in matrix]
            for col in columns]


def bernstein(values):
    # Interpolate in each coordinate separately, then clear a common denominator.
    cols = transform(zip(*values), len(values)-1)
    rows = transform(zip(*cols), len(cols)-1)
    scale = lcm(*(v.denominator for row in rows for v in row))
    return [[int(v*scale) for v in row] for row in rows]


def bisect(coeffs):
    # de Casteljau at 1/2, scaled by 2**degree to stay integral.
    levels = [coeffs]
    while len(levels[-1]) > 1:
        row = levels[-1]
        levels.append([a+b for a,b in zip(row,row[1:])])
    n = len(coeffs)-1
    left = [r[0] << (n-i) for i,r in enumerate(levels)]
    right = [r[-1] << (n-i) for i,r in enumerate(levels)][::-1]
    return left,right


def positive_boxes(net, split_both):
    stack = [(net,0)]
    leaves = 0
    while stack:
        a, depth = stack.pop()
        if min(map(min,a)) > 0:
            leaves += 1
            continue
        if depth >= 48 or max(map(max,a)) <= 0:
            raise ValueError('positivity unproved')
        split_y = split_both and depth % 2 == 1
        lines = a if split_y else list(zip(*a))
        halves = [bisect(row) for row in lines]
        for side in (0,1):
            sub = [pair[side] for pair in halves]
            stack.append((sub if split_y else list(zip(*sub)), depth+1))
    return leaves


def homogeneous_laguerre(x, y, degree, charge):
    # 2^k k! x^k L_k^(charge/2-1)(y/x).
    h = [1,charge*x-2*y]
    for k in range(1,degree):
        h.append(((4*k+charge)*x-2*y)*h[-1] - 2*k*(2*k+charge-2)*x*x*h[-2])
    return h


def verify():
    import sys
    data = json.loads(Path(sys.argv[1]).read_text())
    terms = data['terms']
    degree = max(i+j for i,j,w in terms)
    gap = Q(data['gap'])
    wedge = data['wedge']
    charge = data['charge']
    if type(wedge) != int or not ((charge == 2 and 0 < gap < 1 <= wedge)
                                  or (charge in (6,9,10,11,13) and 1 < gap < wedge)):
        raise ValueError('incorrect problem')
    if not all(type(w) is int and 0 <= i < j and i+j <= degree
               and (i+j)%2 == 1 for i,j,w in terms):
        raise ValueError('invalid Fourier basis')
    origin = sum(w for i,j,w in terms)
    if origin <= 0:
        raise ValueError('nonpositive origin')
    # Common positive multiple of the exchange-symmetrized normalized products.
    normalizers=[1]
    for k in range(degree):
        normalizers.append(normalizers[-1]*(charge+2*k))
    scale=normalizers[-1]**2
    weights = [(i,j,w*(scale//(normalizers[i]*normalizers[j])))
               for i,j,w in terms]

    # Prove a uniform lower margin in units of the origin on each compactified domain.
    margin=Q(origin,10**12)
    def evaluate(x, u, v):
        den = lcm(x.denominator,u.denominator,v.denominator)
        xx,uu,vv = (int(t*den) for t in (x,u,v))
        left = homogeneous_laguerre(xx,uu,degree,charge)
        right = homogeneous_laguerre(xx,vv,degree,charge)
        powers = [xx**k for k in range(degree+1)]
        val = sum(w*powers[degree-i-j]*(left[i]*right[j]+left[j]*right[i])
                  for i,j,w in weights)
        return Q(val,den**degree)-2*scale*margin

    lo, hi = pi_bounds()
    # x = (2*wedge*lo)/t, r = |spin|/energy, t = 2*pi*energy.
    # After homogenization the degree in each rectangle coordinate is <= degree.
    start = 2*wedge*lo
    unit = grid(Q(0),Q(1),degree)
    values = [[evaluate(x,start*(1+r),start*(1-r)) for r in unit] for x in unit]
    counts = {'wedge':positive_boxes(bernstein(values),True)}
    for s in range(wedge):
        ts = grid(2*lo*max(gap,s),2*hi*wedge,degree)
        ks = grid(2*lo*s,2*hi*s,degree if s else 0)
        values = [[evaluate(Q(1),t+k,t-k) for k in ks] for t in ts]
        counts[str(s)] = positive_boxes(bernstein(values),False)
    print(f'Verified M({charge}) <',gap)
    print('Origin (before Gaussian normalization):',origin)
    print('Uniform polynomial margin on each checked chart exceeds',margin)
    print('Strictly positive Bernstein boxes:', counts)


if __name__ == '__main__':
    verify()
