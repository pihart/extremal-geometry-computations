"""Certify a positive finite spinning quadrature by rigorous Arb linear algebra."""
from fractions import Fraction
import json
from pathlib import Path
import sys
from flint import arb, arb_mat, ctx


def normalized(z, alpha, degree):
    values = [arb(1), 1-z/(alpha+1)]
    for k in range(1, degree):
        values.append(((2*k+alpha+1-z)*values[-1]-k*values[-2])/(k+alpha+1))
    return values


def verify(path):
    data = json.loads(Path(path).read_text())
    c, d, gap = data['charge'], data['degree'], Fraction(data['gap'])
    assert c in (8, 10) and d>0 and d%2==1
    basis = [(i, k-i) for k in range(1,d+1,2) for i in range((k+1)//2)]
    assert len(data['nodes']) == len(basis)
    ctx.prec = 1024
    columns = []
    for j,n in data['nodes']:
        assert type(j) is int and type(n) is int and j>=0
        assert Fraction(n,1000)>=max(gap,j)
        a = normalized(2*arb.pi()*(n+1000*j)/1000,c//2-1,d)
        b = normalized(2*arb.pi()*(n-1000*j)/1000,c//2-1,d)
        columns.append([(a[i]*b[k]+a[k]*b[i])/2 for i,k in basis])
    A = arb_mat([list(row) for row in zip(*columns)])
    w = A.solve(arb_mat([[-1]]*len(basis)))
    assert all(v>0 for v in w.entries())
    print('Verified charge',c,'all odd product Laguerres to total degree',d,
          'at gap',gap,'with',len(basis),'positive weights.')


if __name__=='__main__':
    for filename in sys.argv[1:]:
        verify(filename)
