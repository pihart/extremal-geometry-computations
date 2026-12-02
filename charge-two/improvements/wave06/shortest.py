"""Complete exact shortest shells for SPD metrics in one algebraic embedding.

An LDL sphere enumeration with exact comparisons; no chart-list assumption,
floating point, square roots, or fixed coordinate cutoff.
"""
from dataclasses import dataclass
import sympy as s


class OrderedEmbedding:
    def __init__(self, point):
        self.point = point
        self.sign_calls = 0

    def sign(self, value):
        self.sign_calls += 1
        numerator, denominator = s.cancel(value).as_numer_denom()
        ds = self.point.sign(denominator)
        if ds == 0:
            raise ZeroDivisionError('denominator vanishes in selected embedding')
        return self.point.sign(numerator)*ds

    def floor(self, value):
        """Exact floor by an exponentially bracketed integer binary search."""
        lo, hi = -1, 1
        while self.sign(value-lo) < 0:
            hi, lo = lo, 2*lo
        while self.sign(value-hi) >= 0:
            lo, hi = hi, 2*hi
        while hi-lo > 1:
            mid = (lo+hi)//2
            if self.sign(value-mid) >= 0:
                lo = mid
            else:
                hi = mid
        return lo


def exact_ldl(G, field):
    """G=L diag(D) L^T; symmetry/positivity are checked at the embedding."""
    G = s.Matrix(G)
    n = G.rows
    if n == 0 or G.cols != n:
        raise ValueError('nonempty square metric required')
    if any(field.sign(G[i,j]-G[j,i]) != 0 for i in range(n) for j in range(i)):
        raise ValueError('metric is not symmetric at the selected point')
    L, D = s.eye(n), []
    for j in range(n):
        pivot = s.cancel(G[j,j]-sum(L[j,k]**2*D[k] for k in range(j)))
        if field.sign(pivot) <= 0:
            raise ValueError('positive definite metric required')
        D.append(pivot)
        for i in range(j+1,n):
            L[i,j] = s.cancel((G[i,j]-sum(L[i,k]*L[j,k]*D[k] for k in range(j)))/pivot)
    if any(field.sign(v) != 0 for v in G-L*s.diag(*D)*L.T):
        raise RuntimeError('LDL reconstruction failed')
    return G, L, D


@dataclass
class ShortestShell:
    minimum: object
    vectors: tuple
    nodes: int
    sign_calls: int


def shortest_shell(G, point):
    field = OrderedEmbedding(point)
    G, L, D = exact_ldl(G, field)
    n = G.rows
    best = G[0,0]
    for i in range(1,n):
        if field.sign(G[i,i]-best) < 0:
            best = G[i,i]
    shortest = []
    z = [0]*n
    nodes = 0

    def visit(i, tail):
        nonlocal best, shortest, nodes
        if i < 0:
            if not any(z):
                return
            comparison = field.sign(tail-best)
            if comparison < 0:
                best, shortest = tail, []
            if comparison <= 0:
                shortest.append(tuple(z))
            return
        center = s.cancel(-sum(L[j,i]*z[j] for j in range(i+1,n)))
        middle = field.floor(center)
        # Each direction is monotone in squared distance from the center.
        for start, step in ((middle,-1),(middle+1,1)):
            k = start
            while True:
                candidate_tail = s.cancel(tail+D[i]*(k-center)**2)
                nodes += 1
                if field.sign(candidate_tail-best) > 0:
                    break
                z[i] = k
                visit(i-1,candidate_tail)
                k += step
        z[i] = 0

    visit(n-1,s.Integer(0))
    if not shortest or len(shortest) != len(set(shortest)):
        raise RuntimeError('empty or duplicate shortest shell')
    vectors = tuple(sorted(shortest))
    if any(tuple(-a for a in v) not in vectors for v in vectors):
        raise RuntimeError('shortest shell is not centrally symmetric')
    return ShortestShell(s.cancel(best), vectors, nodes, field.sign_calls)
