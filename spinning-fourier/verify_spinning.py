"""Second stdlib proof using monomial expansion in t and squared spin coordinate."""
from fractions import Fraction as Q
from math import comb,factorial,lcm,prod
from pathlib import Path
import json,sys


def power_polynomial(terms, c, d):
    # Normalized L_i has t^k coefficient binom(i,k)(-2)^k / prod_j(c+2j).
    denominator=prod(c+2*j for j in range(d))
    rows=[[comb(i,k)*(-2)**k*(denominator//prod(c+2*j for j in range(k)))
           for k in range(i+1)] for i in range(d+1)]
    coeff={}
    for i,j,w in terms:
        for p,lp in enumerate(rows[i]):
            for q,lq in enumerate(rows[j]):
                # Averaging both exchanges keeps exactly the even powers of k.
                for k in range(0,p+q+1,2):
                    a=sum(comb(p,k-v)*comb(q,v)*(-1)**v
                          for v in range(max(0,k-p),min(q,k)+1))
                    key=(p+q-k,k//2)
                    coeff[key]=coeff.get(key,0)+a*lp*lq*w
    return coeff


def transform(degree,left,right):
    den=lcm(left.denominator,right.denominator)
    a=int(left*den)
    width=int((right-left)*den)
    f=factorial(degree)
    # All entries have the same positive multiplier f * den**degree.
    return [[den**(degree-p)*sum(comb(p,j)*a**(p-j)*width**j*comb(i,j)
                                 *(f//comb(degree,j)) for j in range(min(i,p)+1))
             for p in range(degree+1)] for i in range(degree+1)]


def rectangle(poly,x0,x1,y0,y1):
    m=max(i for i,j in poly)
    n=max(j for i,j in poly)
    a,b=transform(m,x0,x1),transform(n,y0,y1)
    mid=[[sum(row[i]*poly.get((i,j),0) for i in range(m+1)) for j in range(n+1)]
         for row in a]
    return [[sum(x*y for x,y in zip(row,col)) for col in b] for row in mid]


def halves(line):
    n=len(line)-1
    # Explicit half-interval Bernstein restriction, using binomial sums.
    def left(v):
        return [sum(comb(i,j)*v[j] for j in range(i+1))<<(n-i) for i in range(n+1)]
    return left(line),left(line[::-1])[::-1]


def check(net,depth=0,split_angle=False,interval=(Q(0),Q(1))):
    if all(min(row)>0 for row in net):
        return 1
    if depth==50 or min(net[0][0],net[-1][0],net[0][-1],net[-1][-1])<=0:
        raise ValueError(f'unresolved or nonpositive rectangle at depth {depth} in {interval}')
    flip=split_angle and depth%2==1
    columns=net if flip else zip(*net)
    splits=[halves(col) for col in columns]
    count=0
    mid=sum(interval)/2
    for side,half in enumerate(zip(*splits)):
        child=half if flip else list(zip(*half))
        count+=check(child,depth+1,split_angle,interval if flip else ((mid,interval[1]) if side else (interval[0],mid)))
    return count


def atan_bounds(q):
    partial=sum(Q((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(40))
    return partial,partial+Q(1,81*q**81)


def replay(path):
    w=json.loads(path.read_text())
    c,W,g=w['charge'],w['wedge'],Q(w['gap'])
    terms=w['terms']
    if c!=8 or type(W)!=int or not 0<g<W or not terms or not all(
        all(type(v)==int for v in (i,j,a)) and 0<=i<j and (i+j)%2 for i,j,a in terms):
        raise ValueError('invalid input')
    d=max(i+j for i,j,_ in terms)
    p=power_polynomial(terms,c,d)
    origin=p[0,0]
    if origin<=0: raise ValueError('origin')
    lo5,hi5=atan_bounds(5)
    lo239,hi239=atan_bounds(239)
    lo,hi=Q(3141592653589793238462643,10**24),Q(3141592653589793238462644,10**24)
    if not lo<16*lo5-4*hi239<=16*hi5-4*lo239<hi:raise ValueError('pi')
    start=2*lo*W
    # Compactified high-energy wedge. Square the angle to halve its degree.
    wedge={(d-i-2*j,j):a*start.numerator**(i+2*j)*start.denominator**(d-i-2*j)
           for (i,j),a in p.items()}
    safety=10**12
    wedge={key:v*safety for key,v in wedge.items()}
    wedge[0,0]=wedge.get((0,0),0)-origin*start.denominator**d
    counts=[check(rectangle(wedge,Q(0),Q(1),Q(0),Q(1)),split_angle=True)]
    unscaled = p.copy()
    p={key:v*safety for key,v in p.items()}
    p[0,0]-=origin
    intervals = [(Q(a),Q(b)) for a,b in w.get('allowed_intervals', [(g,W)])]
    assert intervals[0][0] == g and intervals[-1][1] == W
    if 'energy_denominator' in w:
        from math import ceil
        m = w['energy_denominator']
        assert m == 9 and w['chiral'] is True and g == Q(13,9)
        for k in range(ceil(g*m),m*W):
            for spin in range(k//m+1):
                if (k-m*spin)%2:
                    continue
                energy=Q(k,m)
                counts.append(check(rectangle(p,2*lo*energy,2*hi*energy,
                                              (2*lo*spin)**2,(2*hi*spin)**2)))
    else:
        for a,b in intervals:
            for s in range(W):
                if max(a,s)>b:
                    continue
                counts.append(check(rectangle(p,2*lo*max(a,s),2*hi*b,
                                              (2*lo*s)**2,(2*hi*s)**2),
                                    interval=(max(a,Q(s)),b)))
    if 'exceptional_spin' in w:
        assert len(intervals) == 2 and w['exceptional_spin'] == 1
        left, right = intervals[0][1], intervals[1][0]
        for spin in range(int(right)+1):
            if spin != 1:
                counts.append(check(rectangle(p,2*lo*max(left,spin),2*hi*right,
                                              (2*lo*spin)**2,(2*hi*spin)**2)))
        # F=e^{-t} P(t,(2 pi spin)^2). Bound its negative part in vacuum units.
        assert w['mass_bound'] == 74
        scale = factorial(48)
        lower = {key:74*scale*v for key,v in unscaled.items()}
        for k in range(49):
            lower[k,0] = lower.get((k,0),0) + origin*(scale//factorial(k))
        counts.append(check(rectangle(lower,2*lo*left,2*hi*right,(2*lo)**2,(2*hi)**2)))
    print(path.name,'origin',sum(a for _,_,a in terms),'finite and tail charts verified:',len(counts),'Bernstein leaves:',sum(counts),flush=True)


if __name__=='__main__':
    for name in sys.argv[1:]:replay(Path(name))
