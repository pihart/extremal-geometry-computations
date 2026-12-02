#!/usr/bin/env python3
"""Exact seven-coordinate coverage obstruction, Python >=3.10, stdlib only.

A word is (U_bits, V_bits); Y occupies both bits. Every state is its full span.
No input files, saved verdicts, support cutoffs or external solvers are used.
"""
from collections import Counter
from itertools import combinations, product
import json
import platform
import time

PAIRS = tuple(combinations(range(7), 2))


def weight(word):
    return word[0].bit_count() + word[1].bit_count()


def orthogonal(left, right):
    return ((left[0] & right[1]).bit_count()
            + (left[1] & right[0]).bit_count()) % 2 == 0


def extensions(span, known, first, second, kind):
    """Exhaust all witnesses for a missing type, modulo fresh-coordinate labels."""
    available = [i for i in range(known) if i not in (first, second)]
    for fresh in range(3):
        for old in combinations(available, 2 - fresh):
            support = (first, second) + old + tuple(range(known, known + fresh))
            for labels in product((0, 1), repeat=4 - fresh):
                if labels[0] ^ labels[1] != kind:
                    continue
                bits = [0, 0]
                for i, label in zip(support, labels + (0,) * fresh):
                    bits[label] |= 1 << i
                word = tuple(bits)
                if not all(orthogonal(word, z) for z in span):
                    continue
                coset = tuple((word[0] ^ a, word[1] ^ b) for a, b in span)
                if any(weight(z) < 4 or (z[0] == z[1] and z[0].bit_count() == 2)
                       for z in coset):
                    continue
                yield tuple(sorted(span + coset)), known + fresh


def supplied_types(span):
    supplied = set()
    for a, b in span:
        if weight((a, b)) == 4:
            for first, second in PAIRS:
                if (a | b) >> first & 1 and (a | b) >> second & 1:
                    kind = ((b >> first) ^ (b >> second)) & 1
                    supplied.add((first, second, kind))
    return supplied


def verify():
    start = time.perf_counter()
    seen = set()
    by_known = Counter()
    by_depth = Counter()
    edges = 0

    def visit(span, known, depth):
        nonlocal edges
        key = (known, span)
        if key in seen:
            return
        seen.add(key)
        by_known[known] += 1
        by_depth[depth] += 1
        supplied = supplied_types(span)
        best = None
        for first, second in PAIRS:
            for kind in (0, 1):
                if (first, second, kind) in supplied:
                    continue
                children = list(extensions(span, known, first, second, kind))
                if not children:
                    return  # This required coverage is impossible.
                if best is None or len(children) < len(best):
                    best = children
        if best is None:
            raise RuntimeError('Unresolved state covers all seven coordinates')
        edges += len(best)
        for child, new_known in best:
            visit(child, new_known, depth + 1)

    # Seven distinguished coordinates, with a tetrad on the first four.
    visit(((0, 0), (15, 0)), 7, 0)
    return {
        'result': 'Every branch has an impossible required coverage',
        'python': platform.python_version(),
        'states': len(seen),
        'retained_extensions': edges,
        'states_by_known_coordinates': dict(sorted(by_known.items())),
        'states_by_additions': dict(sorted(by_depth.items())),
        'seconds': time.perf_counter() - start,
    }


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2))
