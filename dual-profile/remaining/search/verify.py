"""Verify radial Berge-Martinet certificates using only integer/rational arithmetic."""
import argparse
import json
from fractions import Fraction as Q
from math import comb, factorial, lcm
from pathlib import Path


def laguerre_sum(weights, alpha):
    """Ascending power coefficients of the weighted odd Laguerre sum."""
    p = [Q(0)] * (2 * len(weights))
    for i, weight in enumerate(weights):
        m = 2 * i + 1
        # At j=m the binomial coefficient is 1. Descending j increments
        # its bottom argument, even when its top argument m+alpha is half-integral.
        binomial = Q(1)
        for j in range(m, -1, -1):
            p[j] += weight * (-1)**j * binomial / factorial(j)
            binomial *= (alpha + j) / (m - j + 1)
    return p


def affine_coefficients(p, left, width):
    """Integer coefficients proportional to p(left + width*x) by a positive factor."""
    n = len(p) - 1
    den = lcm(*(q.denominator for q in p))
    scale = lcm(left.denominator, width.denominator)
    a, w = int(left * scale), int(width * scale)
    scaled = [int(q * den) * scale**(n-k) for k, q in enumerate(p)]
    powers = [a**k for k in range(n+1)]
    return [w**j * sum(scaled[k] * comb(k, j) * powers[k-j] for k in range(j, n+1))
            for j in range(n+1)]


def nonnegative_on_interval(p, left, right):
    """Prove nonnegativity on the closed interval by recursive Bernstein subdivision."""
    n = len(p) - 1
    t = affine_coefficients(p, left, right-left)
    # Bernstein control values multiplied by n! and the common affine scale.
    scaled = [x * factorial(j) * factorial(n-j) for j, x in enumerate(t)]
    controls = [sum(comb(i, j) * scaled[j] for j in range(i+1)) for i in range(n+1)]

    def check(q, depth):
        if min(q) >= 0:
            return 1
        if min(q[0], q[-1]) < 0 or depth == 40:
            raise ValueError(f'interval proof failed on [{left}, {right}]')
        lower, upper = [], []
        while q:
            shift = len(q)-1
            lower.append(q[0] << shift)
            upper.append(q[-1] << shift)
            q = [a+b for a, b in zip(q, q[1:])]
        return check(lower, depth+1) + check(upper[::-1], depth+1)

    return check(controls, 0)


def verify(data, envelope_test=None):
    if data.get("multiples", 1) != 1 and envelope_test is None:
        raise ValueError("grouped certificate requires multiples.py")
    n, c, eta = data['n'], Q(data['C']), Q(data['eta'])
    heights = list(map(Q, data['heights']))
    weights = list(map(Q, data['weights']))
    k = (len(heights)-1)//2
    if (type(n) is not int or n < 2 or c <= 0 or not 0 < eta < Q(2, n-1)
            or eta >= 1 or not weights or len(heights) != 2*k+1 or k < 1
            or heights[-1] < 0 or any(a < b for a, b in zip(heights, heights[1:]))):
        raise ValueError('invalid rank, cutoff, partition, weights or heights')
    budget = max(heights[0], n*heights[k+1],
                 *(heights[i]+(n-1)*heights[2*k+1-i] for i in range(1, k+1)))
    p = laguerre_sum(weights, Q(n-2, 2))
    margin = -p[0] - 2*(2**n-1)*budget
    if margin <= 0:
        raise ValueError(f'insufficient origin margin {margin}')
    edges = [c] + [c*(2-eta+i*eta/k) for i in range(2*k+1)]
    taylor_degree = max(63, len(p)-1)
    expo = [Q(1, 2**j * factorial(j)) for j in range(taylor_degree+1)]
    leaves = []
    for h, lo, hi in zip(heights, edges, edges[1:]):
        g = [h*x for x in expo]
        for j, x in enumerate(p):
            g[j] -= x
        if envelope_test is None:
            leaves.append(nonnegative_on_interval(g, lo, hi))
        else:
            leaves.append(envelope_test(g, p, lo, hi))
    neg = [-x for x in p]
    tail = max(Q(600), edges[-1])
    leaves.append(nonnegative_on_interval(neg, edges[-1], tail))
    if min(affine_coefficients(neg, tail, Q(1))) < 0:
        raise ValueError('tail coefficients have mixed signs')
    return budget, margin, sum(leaves)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('certificates', type=Path, nargs='+')
    for path in parser.parse_args().certificates:
        data = json.loads(path.read_text())
        budget, margin, leaves = verify(data)
        print(f"PASS {path.name}: rank {data['n']}, 2πd = {data['C']}, "
              f"class bound = {budget}, strict margin = {margin}, Bernstein leaves = {leaves}")
