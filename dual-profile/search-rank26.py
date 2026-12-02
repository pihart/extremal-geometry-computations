"""Fit two rank-26 test polynomials and independently check the rational witness."""
import argparse
import json
from bisect import bisect_right
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import zip_longest
from math import comb
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from flint import ctx
import numpy as np
from scipy.optimize import linprog

import verify
from weighted_counts import weighted_row

HERE = Path(__file__).resolve().parent
RANK = 26


def basis_polynomial(weights, transform):
    coefficients = [0] * (2 * len(weights))
    for j, w in enumerate(weights):
        k = 2*j + 1
        coefficients[k] = w * comb(k + RANK//2 - 1, k)
    poly, dual = transform(RANK, coefficients)
    assert dual == -poly
    return poly


def fit(cert, inputs, high_archive):
    from independent_fourier import transform
    from polynomial_tools import signed_uppers

    cutoff = F(inputs['trial_cutoff'])
    edges = list(map(F, cert['grid']))
    weighted = next(row for row in cert['rows'] if row['type'] == 'weighted')
    templates = [{'type': 'counts'}, {k: v for k, v in weighted.items() if k != 'price'}]
    rows = [verify.rank26_row(high_archive), weighted_row(RANK, weighted)]
    for percent in (1, 2, 3, 4, 6):
        s = F(percent, 100)
        cosine = s / (2+s)
        cap = int(RANK * (1-cosine**2) / (1-RANK*cosine**2))
        templates.append({'type': 'threshold', 'offset': str(s)})
        rows.append(([1, 2-s, 2+s], [1, F(1,cap)], 1, 0))
    prices = []
    for breaks, values, budget, floor in rows:
        assert floor == 0 and set(breaks) <= set(edges)
        prices.append([values[bisect_right(breaks, e)-1] if e < breaks[-1] else 0
                       for e in edges[:-1]])
    width = 2
    ctx.prec = 768
    gaussian, gaussian_cost = verify.gaussian_allowance(RANK, cutoff, edges, width)
    prices.append(gaussian)
    price_matrix = np.asarray(prices, dtype=float).T
    costs = [float(r[2]) for r in rows] + [float(gaussian_cost)]

    bases, heights = [], []
    for item in inputs['polynomials']:
        weights = list(map(F, item['weights']))
        p = basis_polynomial(weights, transform)
        allowance = -F(str(p(0))) / (2*(2**RANK-1))
        assert allowance > 0
        bases.append([w/allowance for w in weights])
        upper = signed_uppers(p, edges, cutoff, 10**48)
        heights.append(np.asarray(upper, dtype=float)/(1e48*float(allowance)))
    # A convex blend costs one at the origin. Choose the cheapest count
    # weights whose sum majorizes its upper envelope on every interval.
    matrix = np.column_stack([np.array(heights).T, -price_matrix])
    scales = np.maximum(np.max(np.abs(price_matrix), axis=1), 1e-36)
    result = linprog([0, 0, *costs], A_ub=np.maximum(matrix/scales[:,None], -1e8),
                     b_ub=np.full(len(edges)-1, -1e-9),
                     A_eq=[[1, 1, *([0]*len(costs))]], b_eq=[1],
                     bounds=(0, None), options={'primal_feasibility_tolerance': 1e-10})
    if not result.success or result.fun >= 1:
        raise RuntimeError(f'No numerical proposal with budget below one: {result.message}')
    blend = [F(str(x)) for x in result.x[:2]]
    coefficients = []
    with localcontext() as context:
        context.prec = 32
        for pair in zip_longest(*bases, fillvalue=0):
            q = sum(a*w for a, w in zip(blend, pair))
            coefficients.append(str(Decimal(q.numerator)/Decimal(q.denominator)))
    witness = dict(cert, threshold=inputs['trial_cutoff'], odd_laguerre_coefficients=coefficients,
                   rows=[dict(r, price=str(x)) for r, x in zip(templates, result.x[2:-1]) if x>0],
                   gaussian=[str(width), str(result.x[-1])])
    print('Blend:', *(float(x) for x in blend), 'LP budget:', result.fun, flush=True)
    return witness


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('native_archive', type=Path)
    parser.add_argument('higher_rank_archive', type=Path)
    parser.add_argument('--output', type=Path, help='write the witness after its exact check')
    args = parser.parse_args()
    verify.verify_hash(args.native_archive, verify.NATIVE_HASH)
    with TemporaryDirectory() as tmp, ZipFile(args.native_archive) as archive:
        archive.extractall(tmp)
        native = Path(tmp)/'native'
        sys.path[:0] = [str(native), str(Path(tmp)/'support')]
        inputs = verify.read(HERE/'search-rank26-inputs.json')
        cert = fit(verify.read(HERE/'rank26.json'), inputs, args.higher_rank_archive)
        verify.check(cert, native, None, args.higher_rank_archive)
    if args.output:
        args.output.write_text(json.dumps(cert, indent=2)+'\n')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    main()
