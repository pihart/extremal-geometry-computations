"""Exact real solutions of finite rational polynomial systems, without radicals.

Uses rational Groebner bases and univariate real-root isolation in Sympy.
No complexity/practicality guarantee and no floating-point fallback.
"""
from dataclasses import dataclass
from itertools import count
import sympy as s


def _basis(polynomials, variables):
    return s.groebner(polynomials, *variables, order='lex', domain=s.QQ)


def _eliminant(basis, variable):
    candidates = [p.as_expr() for p in basis.polys
                  if p.as_expr().free_symbols <= {variable}]
    if not candidates:
        raise RuntimeError('missing univariate eliminant')
    result = s.Poly(candidates[0], variable, domain=s.QQ)
    for p in candidates[1:]:
        result = s.gcd(result, s.Poly(p, variable, domain=s.QQ))
    return result.monic()


def _interval_value(poly, interval):
    """Rational interval Horner evaluation, including negative intervals."""
    a, b = interval
    lo = hi = s.Rational(0)
    for coefficient in poly.all_coeffs():
        products = (lo*a, lo*b, hi*a, hi*b)
        lo, hi = min(products)+coefficient, max(products)+coefficient
    return lo, hi


@dataclass
class RealPoint:
    representation: object
    interval: tuple

    def encoding(self):
        """Portable rational-polynomial/common-real-embedding certificate."""
        rep = self.representation
        return dict(variables=[str(v) for v in rep.variables],
                    polynomial_coefficients=[str(c) for c in rep.polynomial.all_coeffs()],
                    coordinate_coefficients=[
                        [str(c) for c in s.Poly(h, rep.parameter, domain=s.QQ).all_coeffs()]
                        for h in rep.coordinates],
                    isolating_interval=[str(a) for a in self.interval],
                    coefficient_order='descending')

    def sign(self, expression):
        """Exact -1/0/+1 for a rational polynomial at this point."""
        rep = self.representation
        f = rep.reduce(expression)
        a, b = self.interval
        if a == b:
            return int(s.sign(f.eval(a)))
        common = s.gcd(rep.polynomial, f)
        if common.degree() > 0 and common.count_roots(a, b):
            return 0
        while True:
            lo, hi = _interval_value(f, (a, b))
            if lo > 0:
                return 1
            if hi < 0:
                return -1
            a, b = rep.polynomial.refine_root(a, b, eps=(b-a)/2)
            self.interval = (a, b)


@dataclass
class Representation:
    variables: tuple
    parameter: object
    polynomial: object
    coordinates: tuple
    separating_index: int

    def reduce(self, expression):
        # Validate rational-polynomial input before simultaneous substitution.
        expression = s.Poly(expression, *self.variables, domain=s.QQ).as_expr()
        value = expression.subs(dict(zip(self.variables, self.coordinates)), simultaneous=True)
        return s.Poly(value, self.parameter, domain=s.QQ).rem(self.polynomial)

    def real_points(self):
        result = []
        for interval, multiplicity in self.polynomial.intervals():
            if multiplicity != 1:
                raise RuntimeError('non-squarefree representation')
            a, b = interval
            # Sympy intervals can share an endpoint with a separate rational
            # root. Closed-interval gcd root counts require excluding it.
            while a != b and (self.polynomial.eval(a) == 0 or self.polynomial.eval(b) == 0):
                a, b = self.polynomial.refine_root(a, b, eps=(b-a)/2)
            interval = (a, b)
            if self.polynomial.count_roots(a, b) != 1:
                raise RuntimeError('interval does not isolate one root')
            result.append(RealPoint(self, interval))
        return result


def solve_finite(polynomials, variables):
    """Return a complete univariate representation, or None for the empty set.

    Reject positive-dimensional systems. Nonreduced finite inputs are accepted:
    coordinate eliminants are squarefreed before searching for shape position.
    """
    variables = tuple(variables)
    if not variables or len(set(variables)) != len(variables):
        raise ValueError('distinct nonempty variables required')
    original = _basis(polynomials, variables)
    if list(original) == [1]:
        return None
    if not original.is_zero_dimensional:
        raise ValueError('finite zero-dimensional system required')
    squarefree = []
    for variable in variables:
        order = tuple(v for v in variables if v != variable)+(variable,)
        elimination = _basis(list(original), order)
        squarefree.append(_eliminant(elimination, variable).sqf_part().as_expr())
    radical = _basis(list(original)+squarefree, variables)
    t = s.Dummy('parameter')
    for k in count():
        linear = sum(s.Integer(k)**i*v for i, v in enumerate(variables))
        lifted = _basis(list(radical)+[t-linear], variables+(t,))
        p = _eliminant(lifted, t)
        coordinates = tuple(lifted.reduce(v)[1] for v in variables)
        if any(h.free_symbols - {t} for h in coordinates):
            continue
        if s.gcd(p, p.diff()).degree() != 0:
            raise RuntimeError('radicalization failed')
        rep = Representation(variables, t, p, coordinates, k)
        # Both directions: shape equations belong to lifted ideal, and the
        # parameterized points satisfy every generator of that ideal.
        if lifted.reduce(p.as_expr())[1] != 0:
            raise RuntimeError('eliminant membership failed')
        if any(lifted.reduce(v-h)[1] != 0 for v, h in zip(variables, coordinates)):
            raise RuntimeError('coordinate membership failed')
        if any(rep.reduce(f).as_expr() != 0 for f in radical):
            raise RuntimeError('parameterization substitution failed')
        if s.Poly(t-sum(s.Integer(k)**i*h for i, h in enumerate(coordinates)), t,
                  domain=s.QQ).rem(p).as_expr() != 0:
            raise RuntimeError('separating-form identity failed')
        return rep


def solve_transverse(system, saturation):
    """All real roots retained by a wave04 saturated transverse branch."""
    rep = solve_finite(list(saturation['basis']), system['variables'])
    if rep is None:
        return []
    if any(rep.reduce(f).as_expr() != 0 for f in system['polynomials']):
        raise RuntimeError('original compatibility equations failed')
    if s.gcd(rep.polynomial, rep.reduce(saturation['guard'])).degree() != 0:
        raise RuntimeError('guard vanishes at a retained complex root')
    return rep.real_points()
