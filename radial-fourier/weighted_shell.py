"""Weight and count budget for the distinct positive opposite pairs of a class."""
from fractions import Fraction as Q
from importlib import import_module
from itertools import accumulate, product
from math import lcm

wide = import_module("continuation-wide")


def prepare(n, eta, k, units, conditional=False):
    edges, rows = wide.budget_rows(n, eta, k, True)
    # The expression uv - n(u-2)(v-2) is affine in each variable.
    ends = [Q(2) if conditional else 2-eta, 2+eta]
    if max(u*v-n*(u-2)*(v-2) for u,v in product(ends,repeat=2)) > 8:
        raise ValueError("pair-weight comparison fails")
    def coefficient(u):
        A = Q(1,n) - (1-2/u)**2
        if A <= 0:
            raise ValueError("nonpositive projector weight")
        return A
    def cost(A):
        return int(units*A/(1-Q(1,n)+A))
    if type(units) != int or units < 1:
        raise ValueError("invalid weight scale")
    costs = [0]
    for a,b in zip(edges[1:],edges[2:]):
        if conditional and b <= 2:
            costs.append(0)  # Only a shortest member can belong here.
        else:
            costs.append(cost(coefficient(b) if conditional else min(coefficient(a),coefficient(b))))
    if not conditional:
        # The initial interval below 2-eta can contain only a solitary pair.
        bins = [(right, min(coefficient(left), coefficient(right)))
                for left, right in zip(edges[1:], edges[2:])]
        for i, (b_i, A_i) in enumerate(bins):
            for b_j, A_j in bins[i:]:
                if b_i + b_j <= 4:
                    continue
                F_ij = Q(1, n) - (b_i + b_j - 4)**2 / (4*b_i*b_j)
                if F_ij <= 0 or F_ij**2 < A_i*A_j:
                    raise ValueError(f"bin pair fails projector test: {b_i}, {b_j}")
    if min(costs[k+1:] if conditional else costs[1:]) <= 0:
        raise ValueError("weight precision too low")
    configs = []
    for i,row in enumerate(rows):
        j = max(i,2*k+1-i)
        increments = list(row)
        increments[i] -= 1
        first_cost = costs[i]
        if conditional and i:
            a = edges[i+1]
            products = []
            for b in edges[j+1:]:
                B = Q(1,n)-(a+b-4)**2/(4*a*b)
                if B <= 0:
                    raise ValueError("short-member product nonpositive")
                products.append(B**2/coefficient(b))
            first_cost = cost(min(products))
        configs.append((i,j,list(accumulate(increments)),first_cost))
    return edges,costs,configs


def budget_exact(h, units, costs, configs):
    """Integer DP over total rounded weight and the number of additional members."""
    den = lcm(*(v.denominator for v in h))
    scores = [int(v*den) for v in h]
    best = scores[0]
    for i,j,caps,first_cost in configs[1:]:
        remaining = units-first_cost
        maxc = min(caps[-1],remaining//min(costs[j:]))
        # dp[c][w] is the best score with exactly c members using at most w units.
        dp = [[0]*(remaining+1)]+[[-1]*(remaining+1) for _ in range(maxc)]
        for t in range(j,len(h)):
            q, val = costs[t],scores[t]
            for c in range(1,min(caps[t],maxc)+1):
                prev, cur = dp[c-1],dp[c]
                for w in range(q,remaining+1):
                    if prev[w-q] >= 0:
                        cur[w] = max(cur[w],prev[w-q]+val)
        best=max(best,scores[i]+max(row[-1] for row in dp))
    return Q(best,den)


def worst_patterns(h, units, costs, configs):
    """Floating DP with traceback; only used as a separation oracle in the search."""
    import numpy as np
    size = len(h)
    row = [0]*size
    row[0] = 1
    yield row
    for i,j,caps,first_cost in configs[1:]:
        rem = units-first_cost
        maxc = min(caps[-1],rem//min(costs[j:]))
        dp = np.full((maxc+1,rem+1),-np.inf)
        dp[0,:] = 0
        history = []
        for t in range(j,size):
            q = costs[t]
            used = np.zeros(dp.shape,dtype=bool)
            for c in range(1,min(caps[t],maxc)+1):
                a = dp[c-1,:-q]+h[t]
                take = a > dp[c,q:]
                used[c,q:] = take
                np.maximum(dp[c,q:],a,out=dp[c,q:])
            history.append(used)
        c,w = int(np.argmax(dp[:,-1])),rem
        row = [0]*size
        row[i] = 1
        for t in reversed(range(j,size)):
            while c and history[t-j][c,w]:
                row[t] += 1
                c,w = c-1,w-costs[t]
        if c:
            raise RuntimeError('traceback inconsistency')
        yield row
