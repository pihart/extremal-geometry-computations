"""Exact 26-dimensional verification. Requires only Python 3.9+."""
import json
from fractions import Fraction as F
from pathlib import Path
from exact_shells import inverse, multiply, transpose, enumerate_shells, dot


def determinant(A):
    """Integer determinant via fraction-free Gaussian elimination."""
    M = [row[:] for row in A]
    prev, sign = 1, 1
    for k in range(len(M)-1):
        idx = next(i for i in range(k,len(M)) if M[i][k])
        if idx != k:
            M[k],M[idx] = M[idx],M[k]
            sign = -sign
        pivot = M[k][k]
        for i in range(k+1,len(M)):
            for j in range(k+1,len(M)):
                num = pivot*M[i][j]-M[i][k]*M[k][j]
                assert num%prev == 0
                M[i][j] = num//prev
        prev = pivot
    return sign*M[-1][-1]


def circulant(first_column):
    return [[first_column[(i-j)%13] for j in range(13)] for i in range(13)]


def run():
    data = json.loads(Path(__file__).with_name('full_metric.json').read_text())
    T = data['enumeration_basis_rows']
    assert abs(determinant(T)) == 1
    den = data['denominator']
    g0 = data['symmetric_column_half']
    b1 = data['skew_column_half']
    G = circulant([F(n,den) for n in g0+g0[:0:-1]])
    B = circulant([F(n,den) for n in [0]+b1+[-v for v in reversed(b1)]])
    assert all(G[i][i]>sum(abs(G[i][j]) for j in range(13) if j!=i) for i in range(13))
    A = circulant([0,1,1,2,-2,-1,2,-2,1,2,-2,-1,-1])
    Ginv = inverse(G)
    # Map each reduced integer basis vector to (x,y+Bx) in energy coordinates.
    xx,yy,coords = [],[],[]
    for row in T:
        x,k = row[:13],row[13:]
        y = [dot(w,x)+5*v for w,v in zip(A,k)]
        xx.append(x)
        yy.append([v+dot(w,x) for v,w in zip(y,B)])
        coords.append(x+y)
    qx = multiply(multiply(xx,G),transpose(xx))
    qy = multiply(multiply(yy,Ginv),transpose(yy))
    Q = [[(u+v)/10 for u,v in zip(rowx,rowy)] for rowx,rowy in zip(qx,qy)]
    cap = F(data['energy_cutoff'])
    spectrum = {}
    witness = {}
    for gap,h in enumerate_shells(Q, cap):
        if not gap: continue
        x_y = [dot(col,h) for col in transpose(coords)]
        spin_num = dot(x_y[:13],x_y[13:])
        assert spin_num%5==0
        key = (gap,spin_num//5)
        witness.setdefault(key,x_y)
        spectrum[key] = spectrum.get(key,0)+1
    shortest = min(d for d,_ in spectrum)
    scalar = min(d for d,k in spectrum if k==0)
    print('spectral gap:',shortest, float(shortest))
    print('scalar gap:',scalar,float(scalar))
    print('spectral shell by spin:',[(k,c) for (d,k),c in spectrum.items() if d==shortest])
    print('shortest scalar vector (x,y):',witness[scalar,0])
    print('vectors through the cutoff:', sum(spectrum.values()))
    assert shortest == F(data['expected_spectral']) == scalar == F(data['expected_scalar'])
    assert shortest > F(15013, 10000) and sum(spectrum.values()) == 442
    assert spectrum[shortest, 0] == sum(count for (value, _), count in spectrum.items() if value == shortest) == 26
    return shortest,scalar


if __name__ == '__main__':
    run()
