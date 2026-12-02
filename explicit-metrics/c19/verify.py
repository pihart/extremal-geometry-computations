"""Certify a cyclic charge-19 gluing by rational arithmetic and bounded enumeration."""
import json
import os
from pathlib import Path
import subprocess
import tempfile
import sympy as sp

HERE = Path(__file__).resolve().parent
GRAPH = [1,1,0,0,1,2,2,3,1,3,1,0,3,2,1,0,2,2,2]
PARAM = [-53,-33,-24,-36,41,5,-36,13,45,2,3,-53,4,-24,-20,9,56,49,-55]
n = 19


def circulant(column):
    return sp.Matrix(n, n, lambda i,j: column[(i-j)%n])


def main():
    A = circulant(GRAPH)
    I = sp.eye(n)
    D = A.T*A-I
    assert all(k%4 == 0 for k in D) and all(k%8 == 0 for k in D.diagonal())
    T = circulant(PARAM)/1000
    W = T*T.T
    margin = I/16-W
    assert all(margin[:k,:k].det(method="domain-ge") > 0 for k in range(1,n+1))
    C = (I-W).inv()*(I+W)
    B = 2*(I-W).inv()*T
    assert C == C.T and C*C - B*B.T == I and C*B == B*C
    scale = 10**7
    data = ' '.join(str(sp.floor(v*scale)) for mat in (C,B) for v in mat[:,0])
    with tempfile.TemporaryDirectory() as root:
        exe = Path(root)/'enumerate'
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',
                        HERE/'enumerate.cpp','-o',exe],check=True)
        raw = subprocess.check_output([exe],input=data,text=True)
    best = sp.Rational(185,100)
    witness = None
    multiplicity = 0
    for line in raw.splitlines():
        vals = list(map(int,line.split()))
        assert len(vals)==2*n
        x,y = sp.Matrix(vals[:n]),sp.Matrix(vals[n:])
        assert all(k%4==0 for k in y-A*x)
        assert 0<x.dot(x)+y.dot(y)<=24
        E = (x.dot(C*x)+y.dot(C*y)+2*x.dot(B*y))/8
        if E<best:
            best = E
            multiplicity = 0
            witness = [list(map(int,x)),list(map(int,y))]
        if E == best:
            multiplicity += 1
    assert multiplicity == 1
    assert witness and sp.Rational(18423, 10000) < best < sp.Rational(185, 100)
    assert sum(t*t for t in witness[0]) == sum(t*t for t in witness[1])
    print(json.dumps(dict(gap=str(best),decimal=float(best),minimizing_representatives=multiplicity,witness=witness,
                          spin=(sum(t*t for t in witness[0])-sum(t*t for t in witness[1]))//8),
                     indent=2))


if __name__ == '__main__':
    main()
