"""Exact projective spherical-code bounds on pairs below squared length s."""
from fractions import Fraction as Q
from math import floor


def multiply(a,b):
    r = [Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            r[i+j] += x*y
    return r


def moment(n,k):
    r=Q(1)
    for i in range(k):
        r *= Q(2*i+1,n+2*i)
    return r


def projective_cap(n,s,roots,extra):
    # y=<x,x'>². The polynomial is nonpositive at all off-diagonal y.
    rho = 1-Q(1,2)/s
    poly = [-rho*rho,1]
    if extra:
        poly = [0]+poly
    for r in roots:
        poly = multiply(poly,[r*r,-2*r,1])
    # Reconstruct coefficients in the spherical orthogonal basis using
    # monic polynomials orthogonal for y ~ Beta(1/2,(n-1)/2).
    moms = [moment(n,i) for i in range(2*len(poly))]
    def inner(a,b):
        return sum(v*w*moms[i+j] for i,v in enumerate(a) for j,w in enumerate(b))
    basis=[]
    for k in range(len(poly)):
        b=[Q(0)]*k+[Q(1)]
        for v,norm in basis:
            multiple=inner(b,v)/norm
            for i,c in enumerate(v):
                b[i]-=multiple*c
        norm=inner(b,b)
        if inner(poly,b)<0 or sum(b)<=0:
            raise ValueError('not positive definite')
        basis.append((b,norm))
    mean=inner(poly,[1])
    if mean<=0:
        raise ValueError('nonpositive mean')
    return floor(sum(poly)/mean)


def make_caps(n,endpoints):
    import numpy as np
    results=[]
    for s in endpoints:
        best=None
        rho2=float((1-Q(1,2)/s)**2)
        for k in range(1,5):
            for extra in [0,1]:
                # Maximize mean((y-rho²)*y^extra*q²) subject to q(1)=1.
                mom=[float(moment(n,i)) for i in range(2*k+extra+2)]
                M=np.array([[mom[i+j+extra+1]-rho2*mom[i+j+extra] for j in range(k+1)] for i in range(k+1)])
                q=np.linalg.solve(M,np.ones(k+1))
                roots=np.roots(q[::-1])
                if max(abs(roots.imag))>1e-8:
                    continue
                rs=[Q(round(float(v)*10**6),10**6) for v in roots.real]
                try:
                    size=projective_cap(n,s,rs,extra)
                except ValueError:
                    continue
                if best is None or size<best[0]:
                    best=(size,rs,extra)
        if best is not None and best[0]<2**n-1:
            results.append(dict(s=str(s),count=best[0],roots=list(map(str,best[1])),extra=best[2]))
    return results


if __name__=='__main__':
    import sys
    for n in map(int,sys.argv[1:]):
        results=make_caps(n,list(map(Q,'1.02 1.05 1.10 1.15 1.20 1.30 1.40'.split())))
        print(n,[(r['s'],r['count']) for r in results])
