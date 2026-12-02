"""Weighted parity bounds for the published Fourier certificates."""
from fractions import Fraction as F
from math import lcm


def verify_projector_weights(n, edges, weights):
    """Bound the centered-projector Gram entries on each pair of intervals."""
    diagonal = 1-F(1,n)
    for i,(u,wi) in enumerate(zip(edges[1:], weights)):
        for v,wj in zip(edges[i+1:], weights[i:]):
            if not wi*wj or u+v < 4:
                continue
            bound = F(1,n) - (u+v-4)**2/(4*u*v)
            assert bound >= 0
            assert bound**2*(1-wi)*(1-wj) >= diagonal**2*wi*wj


def projector_row(n, k):
    edges = [1+F(i,k) for i in range(2*k+1)]
    def weight(u):
        return max(0,1-F(n-1,4)*(u-2)**2/(u-1))/n if u>1 else 0
    weights = [min(weight(u),weight(v)) for u,v in zip(edges,edges[1:])]
    verify_projector_weights(n,edges,weights)
    return edges,weights,F(1),F(0)


def weighted_row(n, row):
    k,eta,unit = row['k'], F(row['eta']), row['units']
    edges = [F(1)]+[2-eta+F(i,k)*eta for i in range(2*k+1)]
    values = list(map(F,row['row']))
    assert len(values)+1 == len(edges) and min(values) >= 0
    D = 1-F(1,n)
    def weight(u):
        A = F(1,n)-(1-2/u)**2
        assert A > 0
        return A/(D+A)
    costs = [0]+[int(unit*min(weight(u),weight(v))) for u,v in zip(edges[1:],edges[2:])]
    verify_projector_weights(n,edges,[F(c,unit) for c in costs])
    assert min(costs[1:]) > 0
    den = lcm(*(v.denominator for v in values))
    scores = [int(v*den) for v in values]
    best = scores[0]  # A pair below 2-eta excludes all others below 2+eta.
    for i in range(1,len(values)):
        # i is the interval of the shortest pair. No further pair can occur
        # below max(i,2k+1-i), by the parallelogram identity.
        first = max(i, 2*k+1-i)
        if first >= len(values):
            best = max(best,scores[i])
            continue
        caps = []
        u = edges[i+1]
        for v in edges[first+1:]:
            A = F(1,n)-(1-2/v)**2
            B = F(1,n)-(u+v-4)**2/(4*u*v)
            assert A>0 and B>=0
            # k ordinary projectors plus (kB/D) times the marked one
            # have nonnegative squared Frobenius norm.
            marked = 1+int((D+A)/(A+B*B/D))
            caps.append(min(marked,int((D+A)/A)))
        remaining = unit-costs[i]
        max_count = min(caps[-1],remaining//min(costs[first:]))
        states = [[0]*(remaining+1)]+[[-1]*(remaining+1) for _ in range(max_count)]
        for j,cap in zip(range(first,len(values)),caps):
            # cap includes the shortest pair itself. Preserve the number
            # available after a smaller-radius prefix and allow repeated bins.
            for count in range(1,min(cap-1,max_count)+1):
                old,new = states[count-1],states[count]
                for budget in range(costs[j],remaining+1):
                    previous = old[budget-costs[j]]
                    if previous >= 0:
                        new[budget] = max(new[budget],previous+scores[j])
        best = max(best,scores[i]+max(v[-1] for v in states))
    return edges,values,F(best,den),F(0)
