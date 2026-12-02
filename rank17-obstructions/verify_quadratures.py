"""Check positive shell quadratures against the original rank-17 class budget."""
from fractions import Fraction
from math import factorial
from pathlib import Path
import json


def laguerre_column(node, degree, denominator):
    # The j-th entry before selection equals (2D)^j j! L_j^(15/2)(node).
    scaled_node = node * denominator
    assert scaled_node.denominator == 1
    previous = 1
    current = 17 * denominator - 2 * int(scaled_node)
    column = []
    for j in range(1, degree + 1):
        if j % 2:
            column.append(current)
        linear = (4*j + 17)*denominator - 2*int(scaled_node)
        previous, current = current, linear*current - 2*j*(2*j + 15)*denominator**2*previous
    return column


def solve_integer_system(rows):
    # Fraction-free elimination. The supplied node order has nonzero pivots.
    matrix = [row.copy() for row in rows]
    size = len(matrix)
    previous_pivot = 1
    for j in range(size - 1):
        pivot = matrix[j][j]
        assert pivot
        for i in range(j + 1, size):
            for k in range(j + 1, size + 1):
                numerator = pivot*matrix[i][k] - matrix[i][j]*matrix[j][k]
                matrix[i][k], remainder = divmod(numerator, previous_pivot)
                assert remainder == 0
            matrix[i][j] = 0
        previous_pivot = pivot
    weights = [Fraction(0)] * size
    for i in reversed(range(size)):
        known = sum(matrix[i][k]*weights[k] for k in range(i + 1, size))
        weights[i] = (matrix[i][-1] - known) / Fraction(matrix[i][i])
    return weights


def exponential_upper(x):
    assert 0 <= x < 100
    polynomial = sum(x**j / factorial(j) for j in range(101))
    return polynomial + x**101 / factorial(101) / (1 - x/102)


def verify(record):
    degree = record['degree']
    cutoff = Fraction(record['C'])
    tail = Fraction(record['tail_multiple']) * cutoff
    nodes = list(map(Fraction, record['nodes']))
    assert degree == 2*len(nodes) - 1 and nodes == sorted(set(nodes))
    assert cutoff <= nodes[0] and cutoff > 0 and tail <= 4*cutoff
    columns = [laguerre_column(node, degree, 10**8) for node in nodes]
    origin = laguerre_column(0, degree, 10**8)
    rows = [list(row) for row in zip(*columns, [-value for value in origin])]
    weights = solve_integer_system(rows)
    assert min(weights) > 0
    for row in rows:
        assert sum(a*b for a, b in zip(row, weights)) == row[-1]
    budget_cost = Fraction(0)
    for node, weight in zip(nodes, weights):
        if node < tail:
            pairs = 17 if node >= 2*cutoff else 1
            budget_cost += weight * exponential_upper(node / 2) / pairs
    assert budget_cost < 2*(2**17 - 1)
    print(f"degree {degree}, C={cutoff}, tail={tail/cutoff}, "
          f"{len(nodes)} positive nodes, cost < {int(budget_cost) + 1}")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    for instance in json.loads(Path(__file__).with_name('quadratures.json').read_text()):
        verify(instance)
