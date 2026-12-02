"""Discover short dual vectors and a trace certificate for a rational Gram matrix."""
import math
import numpy as np
from scipy.optimize import linprog


def vectors(gram, max_norm):
    n = len(gram)
    chol = np.linalg.cholesky(np.linalg.inv(gram)).T
    z = np.zeros(n, dtype=int)
    out = []
    def visit(i, budget):
        if i < 0:
            first = np.flatnonzero(z)
            if len(first) and z[first[0]] > 0:
                out.append(tuple(map(int,z)))
            return
        center = -chol[i,i+1:]@z[i+1:]/chol[i,i]
        half_width = math.sqrt(max(0,budget))/chol[i,i]
        for val in range(math.ceil(center-half_width), math.floor(center+half_width)+1):
            z[i] = val
            visit(i-1, budget-(chol[i,i]*(val-center))**2)
    visit(n-1, max_norm+1e-9)
    return out


def trace_lp(gram, max_norm):
    z = np.array(vectors(gram, max_norm), dtype=int)
    r,c = np.triu_indices(len(gram))
    a = z[:,r]*z[:,c]
    result = linprog(-np.ones(len(z)), A_eq=a.T, b_eq=gram[r,c], bounds=(0,None),method='highs')
    if not result.success:
        return None
    pos = result.x > 1e-8
    return -result.fun,z[pos],result.x[pos]


if __name__ == '__main__':
    import argparse
    import json
    from fractions import Fraction as F
    from pathlib import Path
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('result9_report',type=Path)
    parser.add_argument('--out',type=Path)
    options=parser.parse_args()
    r,c=np.triu_indices(9)
    rows=[]
    for record in json.loads(options.result9_report.read_text())['survivors']:
        gram=np.zeros((9,9),dtype=int)
        gram[r,c]=gram[c,r]=record['G_upper_row_major']
        result=trace_lp(4*gram/record['m'],2.2)
        if result is None:
            raise RuntimeError(f"failed LP for {record['key']}")
        _,z,raw=result
        weights=[F(float(w)).limit_denominator(10**5) for w in raw]
        for i,j in zip(r,c):
            assert sum(w*int(row[i])*int(row[j]) for w,row in zip(weights,z)) == F(4*int(gram[i,j]),record['m'])
        terms=[[str(w),list(map(int,row))] for w,row in zip(weights,z)]
        rows.append(dict(key=record['key'],scale=record['m'],upper=record['G_upper_row_major'],terms=terms))
        print(record['key'],sum(weights),'exact')
    if options.out:
        options.out.write_text(json.dumps(rows,separators=(',',':'))+'\n')
