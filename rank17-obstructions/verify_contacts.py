"""Exact sign checks for forced support intervals. Requires python-flint."""
from fractions import Fraction
import json
from pathlib import Path

from flint import fmpq, fmpq_poly


def number(text):
    rational = Fraction(text)
    return fmpq(rational.numerator, rational.denominator)


def negative_test_polynomial(weights):
    """Build -P in t, with L_j^(15/2) in the standard Laguerre normalization."""
    t = fmpq_poly([0, 1])
    previous = fmpq_poly([1])
    current = fmpq(17, 2) - t
    result = fmpq_poly([])
    for j in range(1, 2*len(weights)):
        if j % 2:
            result -= number(weights[j//2])*current
        previous, current = current, ((2*j+fmpq(17,2)-t)*current - (j+fmpq(15,2))*previous)/(j+1)
    return result


def verify_interval(poly, left, right):
    if left == right:
        return
    pending = [(left,right,0)]
    while pending:
        lower, upper, depth = pending.pop()
        center = (lower+upper)/2
        scaled = poly(fmpq_poly([center,(upper-lower)/2]))
        if scaled[0] > sum(map(abs, scaled.coeffs()[1:])):
            continue
        assert depth < 40, (lower,upper)
        pending.extend([(lower,center,depth+1),(center,upper,depth+1)])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    records = json.loads(Path(__file__).with_name('contact-polynomials.json').read_text())
    for record in records:
        poly = negative_test_polynomial(record['weights'])
        low, start, end = (number(record[k]) for k in ('lo','start','end'))
        assert low == number('15.39') and low <= start < end < 600
        assert poly[0] > 0
        verify_interval(poly, low, start)
        verify_interval(poly, end, fmpq(600))
        assert min(poly(fmpq_poly([600,1])).coeffs()) >= 0
        print(f"PASS degree {poly.degree()}, support required in {start} .. {end}")
