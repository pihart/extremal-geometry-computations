"""Exclude dilations of the pinned rank-17 packing function by Arb interval arithmetic.

Pass the archive's native/oracle17a.json as the sole argument. Requires python-flint.
"""
from functools import lru_cache
from hashlib import sha256
from math import comb
from pathlib import Path
import json
import sys

from flint import arb, arb_poly, ctx, fmpq


def polynomials(weights):
    # Expand normalized L_i^(15/2)(t)/L_i^(15/2)(0), before and after Fourier transform.
    spatial, fourier = [], []
    rising = fmpq(1)
    for j in range(len(weights)):
        if j:
            rising *= fmpq(17, 2) + j - 1
        factor = (-1)**j / rising
        terms = [comb(i, j)*weights[i] for i in range(j, len(weights))]
        spatial.append(factor * sum(terms))
        fourier.append(factor * sum((-1)**i*t for i, t in enumerate(terms, start=j)))
    return arb_poly(spatial), arb_poly(fourier)


def cover(left, right, predicate):
    pending = [(fmpq(left), fmpq(right), 0)]
    leaves = 0
    while pending:
        lower, upper, depth = pending.pop()
        midpoint = (lower + upper)/2
        interval = arb(midpoint, (upper - lower)/2)
        if predicate(interval):
            leaves += 1
        else:
            assert depth < 50, (lower, upper)
            pending.extend([(lower, midpoint, depth + 1), (midpoint, upper, depth + 1)])
    return leaves


def verify(path):
    ctx.prec = 640
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == '1a99b6f5935df4ec3f5c073d90ab1e35c1771fd694da666cf72baea91f7ff08e'
    record = json.loads(raw)
    assert record['n'] == 17 and record['tau'] == '19'
    spatial, fourier = polynomials(list(map(fmpq, record['d'])))
    assert spatial[111] < 0 and fourier[111] > 0
    assert spatial.degree() == fourier.degree() == 111

    @lru_cache(None)
    def translated(side, center):
        polynomial = (spatial, fourier)[side]
        return polynomial(arb_poly([center, 1]))

    def gaussian(side, argument):
        # An integer translation improves conditioning. Its choice cannot affect enclosure.
        center = round(float(argument.mid()))
        return translated(side, center)(argument - center) * (-argument/2).exp()

    volume = 2**9 * arb.pi()**8 / 34459425
    density = fmpq(27252476770541476719613687717, 2000000000000000000000000000000)
    threshold = 4 * (arb(density)/volume)**arb(fmpq(2, 17))
    exact_cutoff = 2*arb.pi()*threshold
    assert arb(fmpq(190920866564, 10**10)) < exact_cutoff < arb(fmpq(190920866565, 10**10))
    parent_density = fmpq(2725247678620912140311, 200000000000000000000000)
    parent_threshold = 4*(arb(parent_density)/volume)**arb(fmpq(2,17))
    assert arb('2.05e-10') < parent_threshold-threshold < arb('2.06e-10')

    # u=29/a exceeds 4 for a<=7. The second Gaussian has argument t=29*(C/a)^2.
    spatial_value = gaussian(0, arb(29))
    assert spatial_value > 0
    def small_scale_test(t):
        return (t/29)**5 * abs(gaussian(1, t)) < spatial_value
    print("tail boxes", cover(210, 2000, small_scale_test))
    assert 2000 >= 2*(fourier.degree() + 5)
    polynomial_majorant = sum(abs(coef)*2000**j for j, coef in enumerate(fourier.coeffs()))
    assert polynomial_majorant*(arb(2000)/29)**5*arb(-1000).exp() < spatial_value

    for cutoff in (exact_cutoff, arb(fmpq(957, 50))):
        assert 29*(cutoff/7)**2 > 210
        def class_cost(scale, u, pairs):
            reciprocal = (cutoff/scale)**arb(fmpq(17, 2))
            origin = spatial(0) - reciprocal*fourier(0)
            value = gaussian(0, scale*u) - reciprocal*gaussian(1, cutoff**2*u/scale)
            return origin + 2*(2**17 - 1)*pairs*value

        singleton = lambda scale: class_cost(scale, arb(1), 1) > 0
        def mixed_classes(scale):
            first = class_cost(scale, arb(fmpq(303, 200)), 1)
            second = class_cost(scale, arb(2), 17)
            return 2*first + 3*second > 0
        print("singleton and mixture boxes", cover(7, 17, singleton), cover(17, 22, mixed_classes))
        assert fourier(0) > 0
        assert spatial(0) - (cutoff/22)**arb(fmpq(17, 2))*fourier(0) > 0
        if cutoff is exact_cutoff:
            assert class_cost(arb(19), arb(2), 17) > 0
    print("PASS")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    verify(Path(sys.argv[1]))
