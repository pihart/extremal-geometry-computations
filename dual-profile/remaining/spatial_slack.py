"""Unused negative terms from the same parent spatial estimate."""
from fractions import Fraction as Q
from flint import fmpq, fmpq_poly
from math import comb
from polynomial_tools import signed_uppers
def additions(n,C,w,p,q,grid):
    N=2**n-1;tau=Q(w['tau'])
    scale=Q(2*N)*(tau/C)**(n//2)/Q(str(q(0)))
    if n in (38,42,48):
        rad=Q(w['radius'])
        h=fmpq_poly([fmpq(str(rad/(rad-1))),fmpq(str(-1/(rad-1)))])
        feats=[h**k for k in w['powers']]
        g=sum((2*fmpq(z)*v for z,v in zip(w['z'],feats)),fmpq_poly())
        for block in w['A']:
            for i,r in enumerate(block):
                for j,b in enumerate(r):
                    g+=2*fmpq(b)*feats[i]*feats[j]
    elif n in (36,44):
        rad=Q(2) # all compact cutoffs in these two inputs are <=2
        assert n==36 or all(Q(k.get('cutoff','2'))<=2 for k in w['kernels'])
    else:
        rad=Q(9,4)
    mult=w.get('primitive_multiples',1)
    unit=10**45
    up=signed_uppers(p,grid,tau,unit)
    prices=[]
    for a,b,u in zip(grid,grid[1:],up):
        z=Q(u,unit)
        if n in (38,42,48) and b<=rad:
            # Bernstein upper bound for the compact diagonal polynomial.
            t=g(fmpq_poly([fmpq(str(a)),fmpq(str(b-a))]))
            d=g.degree()
            z+=max(sum(Q(str(t[j]))*Q(comb(i,j),comb(d,j)) for j in range(i+1)) for i in range(d+1))
        elif (a<rad or (a==rad and n not in (38,42,48))) or any(a<=j*j*rad and b>=j*j for j in range(2,mult+1)):
            prices.append(Q(0));continue
        prices.append(max(Q(0),-z*scale))
    return prices
