"""Rebuild rational bin heights using rigorous enclosures of all stationary values."""
from fractions import Fraction as Q
from math import comb, lcm
from flint import arb, arb_poly, fmpq, fmpq_poly, ctx
from verify import laguerre_sum
from weighted_shell import prepare,budget_exact

def tail(p, left):
    # p(left + s/(1-s)) (1-s)^d in Bernstein coordinates.
    shifted=p(fmpq_poly([left,1]))
    d=p.degree()
    v=[shifted[i]/comb(d,i) for i in range(d+1)]
    den=lcm(*(int(x.q) for x in v))
    todo=[([int(x*den) for x in v],0)]
    while todo:
        row,k=todo.pop()
        if max(row)<=0:continue
        if max(row[0],row[-1])>0 or k>=70:raise ValueError('tail sign')
        a,b=[],[]
        while row:
            exp=len(row)-1
            a.append(row[0]<<exp)
            b.append(row[-1]<<exp)
            row=[u+v for u,v in zip(row,row[1:])]
        todo.extend([(a,k+1),(b[::-1],k+1)])

def compute(w):
    assert not w['caps'] and w['multiples']==1
    n=w['n']; C=Q(w['C']); assert C>0
    edges,costs,configs=prepare(n,Q(w['eta']),w['k'],w['units'],False)
    coeff=laguerre_sum(list(map(Q,w['weights'])),Q(n-2,2))
    p=fmpq_poly([fmpq(str(x)) for x in coeff])
    ctx.prec=768
    repair=Q(0)
    a=4
    try:
        tail(p,fmpq(str(C*edges[-1])))
    except ValueError:
        # Subtract r times the odd broad Gaussian. On the tail the broad
        # term is at least twice the narrow one. Majorize the ratio by
        # 2 P(t) exp(-(1-1/a)t/2) wherever P is positive.
        left=arb(fmpq(str(C*edges[-1])))
        assert (left*(a-1/arb(a))/2).exp()>2*(arb(a)**(arb(n)/2))
        assert (arb(fmpq(str(C)))*(a-1/arb(a))/2).exp()>arb(a)**(arb(n)/2)
        d=2*a*p.derivative()-(a-1)*p
        points=d.complex_roots()
        assert sum(k for _,k in points)==d.degree()
        pp=arb_poly([arb(x) for x in p.coeffs()])
        ts=[left]+[z.real for z,k in points if z.imag.contains(0) and not z.real<left]
        repair=Q(max(0,*(int((2*pp(t)*(-t*(a-1)/(2*a)).exp()*10**40).upper().ceil().unique_fmpz()) for t in ts)),10**40)
    if 'repair' in w:assert Q(w['repair'])==repair
    w['repair']=str(repair)
    der=2*p.derivative()-p
    roots=der.complex_roots()
    assert sum(mult for z,mult in roots)==der.degree()
    poly=arb_poly([arb(x) for x in p.coeffs()])
    def val(t):return poly(t)*(-t/2).exp()
    endpoints=[arb(fmpq(str(C*e))) for e in edges]
    vals=list(map(val,endpoints))
    critical=[(z.real,val(z.real)) for z,m in roots if z.imag.contains(0)]
    unit=10**13
    heights=[]
    for i,(a,b) in enumerate(zip(endpoints,endpoints[1:])):
        bounds=[vals[i],vals[i+1]]+[y for t,y in critical if not(t<a or b<t)]
        heights.append(Q(max(0,*(int((y*unit).upper().ceil().unique_fmpz()) for y in bounds)),unit))
    # The DP admits arbitrary bin heights. Its order-statistic capacities are
    # cumulative and the rounded-down projector costs relax the true budget.
    budget=budget_exact(heights,w['units'],costs,configs)
    margin=-coeff[0]-repair*(2**n-1)-2*(2**n-1)*budget
    if margin<=0:raise ValueError('exact margin '+str(float(margin)))
    return heights,margin
