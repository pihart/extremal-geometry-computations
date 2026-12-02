"""Cumulative Welch bounds for a parity class; verify independent of SciPy."""
import json
import sys
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from verify import affine_coefficients, nonnegative_on_interval, laguerre_sum


def budget_rows(n, eta, k, marked=False):
    if not (n >= 2 and 0 < eta < 1 and k >= 1):
        raise ValueError('invalid geometry parameters')
    edges = [Q(1)] + [2-eta+i*eta/k for i in range(2*k+1)]
    caps = []
    for b in edges[1:]:
        if b < 2:
            caps.append(1)
            continue
        rho = 1-2/b
        if n*rho**2 >= 1:
            raise ValueError('Welch bound inapplicable')
        caps.append(int(n*(1-rho**2)/(1-n*rho**2)))
    rows = []
    for i in range(len(caps)):
        a = [0]*len(caps)
        a[i] = 1
        count = 1
        j = max(i, 2*k+1-i)
        for t in range(j, len(caps)):
            cap = caps[t]
            if marked:
                short, b = edges[i+1], edges[t+1]
                rho2 = (1-2/b)**2
                q2 = (short+b-4)**2/(4*short*b)
                D = 1-Q(1,n)
                A, B = Q(1,n)-rho2, Q(1,n)-q2
                cap = min(cap, 1+int((D+A)/(A+B**2/D)))
            if cap < count:
                raise ValueError('decreasing conditional caps')
            a[t] += cap-count
            count = cap
        rows.append(a)
    return edges, rows


def verify_wide(data):
    n, c, e = data['n'], Q(data['C']), Q(data['eta'])
    h = list(map(Q, data['heights']))
    w = list(map(Q, data['weights']))
    k = (len(h)-1)//2
    if (len(h) != 2*k+1 or any(a < b for a,b in zip(h,h[1:]))
            or h[-1] < 0 or not w or type(n) != int or c <= 0):
        raise ValueError('invalid certificate')
    edges, rows = budget_rows(n,e,k,data.get("marked",False))
    budget = max(sum(u*v for u,v in zip(h,row)) for row in rows)
    p = laguerre_sum(w,Q(n-2,2))
    margin = -p[0]-2*(2**n-1)*budget
    if margin <= 0:
        raise ValueError(f'origin margin {float(margin)}')
    expo = [Q(1,2**j*factorial(j)) for j in range(max(64,len(p)))]
    for bound, l, r in zip(h,edges,edges[1:]):
        g = [bound*x for x in expo]
        for j, x in enumerate(p):
            g[j] -= x
        nonnegative_on_interval(g,c*l,c*r)
    tail = max(Q(600),c*edges[-1])
    neg = [-v for v in p]
    nonnegative_on_interval(neg,c*edges[-1],tail)
    if min(affine_coefficients(neg,tail,Q(1))) < 0:
        raise ValueError('tail ray')
    return budget,margin


if __name__ == '__main__':
    for path in sys.argv[1:]:
        print(path, verify_wide(json.loads(Path(path).read_text())))
