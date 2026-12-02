"""Check integer occupancy budgets, spherical bonuses, and radial polynomial signs."""
from fractions import Fraction as Q
from math import factorial
from shell_caps import projective_cap
from verify import laguerre_sum, nonnegative_on_interval, affine_coefficients

from weighted_shell import prepare,budget_exact


def verify(data):
    n,eta,c=data['n'],Q(data['eta']),Q(data['C'])
    h=list(map(Q,data['heights']))
    if type(n)!=int or n<3 or c<=0 or len(h)<3 or len(h)%2!=1 or min(h)<0 or (not data.get("free_heights",False) and any(a<b for a,b in zip(h,h[1:]))):
        raise ValueError('invalid envelope')
    units = data['units']
    edges,costs,configs=prepare(n,eta,(len(h)-1)//2,units,data.get("conditional",False))
    budget=(2**n-1)*budget_exact(h,units,costs,configs)
    bonuses=[]
    for cap in data['caps']:
        s,b=Q(cap['s']),Q(cap['bonus'])
        if not 1<s<2 or b<0 or cap['extra'] not in [0,1]:
            raise ValueError('invalid shell')
        count=projective_cap(n,s,list(map(Q,cap['roots'])),cap['extra'])
        if count!=cap['count']:
            raise ValueError('incorrect spherical cap')
        budget+=b*count
        bonuses.append((s,b))
    p=laguerre_sum(list(map(Q,data['weights'])),Q(n-2,2))
    margin=-p[0]-2*budget
    if margin<=0:
        raise ValueError(f'origin margin {float(margin)}')
    expo=[Q(1,2**j*factorial(j)) for j in range(max(64,len(p)))]
    for bound,a,b in zip(h,edges,edges[1:]):
        splits=sorted({a,b,*(s for s,v in bonuses if a<s<b)})
        for l,r in zip(splits,splits[1:]):
            height=bound+sum(v for s,v in bonuses if r<=s)
            g=[height*q for q in expo]
            for i,v in enumerate(p):
                g[i]-=v
            if data.get("multiples",1)>1:
                from multiples import grouped_test
                grouped_test(data["multiples"])(g,p,c*l,c*r)
            else:
                nonnegative_on_interval(g,c*l,c*r)
    neg=[-v for v in p]
    tail=max(Q(600),c*edges[-1])
    nonnegative_on_interval(neg,c*edges[-1],tail)
    if min(affine_coefficients(neg,tail,Q(1)))<0:
        raise ValueError('ray')
    return budget,margin


if __name__=='__main__':
    import json,sys
    for path in sys.argv[1:]:
        with open(path) as f:
            print(path,verify(json.load(f)))
