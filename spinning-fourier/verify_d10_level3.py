"""Replay the charge-ten spinning dual for sqrt(3) D10 using integers."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path


RANK = 10
LABELS = [(weight, tag) for weight in range(RANK + 1)
          for tag in range(4 if weight == RANK else 3)]
# Characters of D10*/D10 in the order 0, vector, spinor, other spinor.
CHARACTERS = ((1, 1, 1, 1), (1, 1, -1, -1),
              (1, -1, -1, 1), (1, -1, 1, -1))


def orbit(word, glue):
    weight = sum(x != 0 for x in word)
    if glue < 2:
        return weight, glue
    if weight < RANK:
        return weight, 2
    return weight, 2 + (glue - 2 + word.count(-1)) % 2


def finite_fourier():
    """Sum finite characters directly over target classes of the CRT factors."""
    n = len(LABELS)
    index = {key: i for i, key in enumerate(LABELS)}
    # For source (1^h,0^(10-h)), its ternary pairing is the first h digits' sum.
    counts = [[[[0] * 3 for _ in range(4)] for _ in range(n)]
              for _ in range(RANK + 1)]
    for word in product((-1, 0, 1), repeat=RANK):
        target = [index[orbit(word, glue)] for glue in range(4)]
        residue = 0
        for h in range(RANK + 1):
            for glue in range(4):
                counts[h][target[glue]][glue][residue] += 1
            if h < RANK:
                residue = (residue + word[h]) % 3
    transform = []
    for h, source_glue in LABELS:
        row = []
        for target in range(n):
            poles = [sum(CHARACTERS[source_glue][glue] *
                         counts[h][target][glue][k] for glue in range(4))
                     for k in range(3)]
            assert poles[1] == poles[2]
            row.append(poles[0] - poles[1])
        transform.append(row)
    assert all(sum(transform[i][k] * transform[k][j] for k in range(n)) ==
               (4 * 3**RANK if i == j else 0)
               for i in range(n) for j in range(n))
    return transform


def shortest_shell(weight, glue):
    """Return 24 times the chiral energy and multiplicity for a representative."""
    # An even-sum integer lift of (1^weight,0^(10-weight)) modulo 3.
    vector = [int(j < weight) for j in range(RANK)]
    vector[0] += 3 * (weight % 2)
    # Entries of 'twice' represent twice a member of D10*, modulo 6 D10.
    twice = [2 * x + 3 * int(glue >= 2) for x in vector]
    twice[0] += 6 * int(glue in (1, 3))
    # In each coordinate keep the shortest lift for each parity of the shift.
    # Summing these parities enforces the even-sum condition of D10.
    best = {0: (0, 1)}
    for entry in twice:
        next_best = {}
        for shift_parity in (0, 1):
            r = (entry + 6 * shift_parity) % 12
            length = min(r, 12 - r)
            choices = 2 if r == 6 else 1
            for parity, (norm, count) in best.items():
                key = parity ^ shift_parity
                total = norm + length**2
                ways = count * choices
                if key not in next_best or total < next_best[key][0]:
                    next_best[key] = (total, ways)
                elif total == next_best[key][0]:
                    next_best[key] = (total, next_best[key][1] + ways)
        best = next_best
    return best[0]


def verify_obstruction(transform, shells):
    """Certify full column rank of the Fourier equations over a finite field."""
    n = len(LABELS)
    admissible = [(i, j) for i in range(n) for j in range(i + 1)
                  if (i == j == 0) or
                  ((shells[i][0] - shells[j][0]) % 24 == 0 and
                   shells[i][0] + shells[j][0] > 32)]
    # It suffices to show that the columns are independent after reduction
    # modulo 101. Each column is the strict lower triangle of B M - M^T B.
    prime = 101
    pivots = {}
    for i, j in admissible:
        places = [(i, j)] if i == j else [(i, j), (j, i)]
        column = []
        for u in range(n):
            for v in range(u):
                delta = sum((transform[t][v] if u == s else 0)
                            - (transform[s][u] if v == t else 0)
                            for s, t in places)
                column.append(delta % prime)
        for pivot in sorted(pivots):
            if column[pivot]:
                factor = column[pivot]
                column = [(x - factor*y) % prime
                          for x, y in zip(column, pivots[pivot])]
        pivot = next((row for row, x in enumerate(column) if x), None)
        assert pivot is not None, (i, j)
        inverse = pow(column[pivot], -1, prime)
        pivots[pivot] = [x*inverse % prime for x in column]
    assert len(pivots) == len(admissible) == 72
    print(f'PASS: all 72 columns are independent modulo {prime}; '
          'a coset-comb gap greater than 4/3 is impossible.')


def verify(filename, transform, shells):
    data = json.loads(Path(__file__).with_name(filename).read_text())
    den = data['coefficient_denominator']
    n = len(LABELS)
    coeff = [[0] * n for _ in range(n)]
    for h, b, g, d, v in data['rows']:
        i, j = LABELS.index((h, b)), LABELS.index((g, d))
        assert i >= j and not coeff[i][j] and type(v) is int and v > 0
        coeff[i][j] = coeff[j][i] = v
    assert den > 0 and coeff[0][0] == den
    for i in range(n):
        for j in range(n):
            assert sum(coeff[i][k] * transform[k][j] for k in range(n)) == sum(
                transform[k][i] * coeff[k][j] for k in range(n))
    energy_floor = 3  # shortest nonzero element of the vacuum coset
    first_shell = defaultdict(Fraction)
    for i, (a, m) in enumerate(shells):
        for j, (b, k) in enumerate(shells):
            if not coeff[i][j] or i == j == 0:
                continue
            assert (a - b) % 24 == 0
            energy = Fraction(a + b, 24)
            energy_floor = min(energy_floor, energy)
            if energy == Fraction(4, 3):
                first_shell[(a - b) // 24] += Fraction(coeff[i][j] * m * k, den)
    assert energy_floor == Fraction(4, 3)
    if filename == 'd10-level3-integral-witness.json':
        assert den == 1 and first_shell == {-1: 44, 0: 501, 1: 44}
    print(f'PASS: {len(data["rows"])} coefficient rows, {n} chiral orbits, '
          f'positive Fourier-invariant measure of gap {energy_floor}.')
    print('First shell coefficients by signed spin:', dict(sorted(first_shell.items())))


def verify_physical_doubling():
    first_column = (2192, 10752, -868, -4963, 6692)
    den = 13805
    rotation = [[first_column[(i-j) % 5] for j in range(5)] for i in range(5)]
    assert all(sum(rotation[k][i]*rotation[k][j] for k in range(5)) ==
               (den**2 if i == j else 0) for i in range(5) for j in range(5))
    roots = []
    for i, j in combinations(range(10), 2):
        for a, b in product((-1, 1), repeat=2):
            roots.append(((i, a), (j, b)))
    assert len(roots) == 180
    inner = max(abs(sum(a*b*rotation[i % 5][j % 5] for i, a in left
                        for j, b in right if i//5 == j//5))
                for left in roots for right in roots)
    rho = Fraction(inner, den)
    assert rho == Fraction(4655, 2761) and rho > Fraction(5, 3)
    assert sum(map(abs, first_column)) == 25467
    assert Fraction(25467, den) < 5*rho/4
    assert Fraction(4655**2, 14045904) == rho**2/(rho**2-1) > Fraction(31, 25)**2
    print('PASS: physical doubled D5 example has gap 4655/sqrt(14045904) > 31/25.')


if __name__ == '__main__':
    transform = finite_fourier()
    shells = [shortest_shell(*lab) for lab in LABELS]
    verify('d10-level3-witness.json', transform, shells)
    verify('d10-level3-integral-witness.json', transform, shells)
    verify_obstruction(transform, shells)
    verify_physical_doubling()
