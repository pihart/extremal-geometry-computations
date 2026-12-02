"""Exact shell certificate for rotations of the three diagonal Leech-section gluings."""
from pathlib import Path
from fractions import Fraction as F
from math import lcm, isqrt
import subprocess, tempfile, json, sys
from io import StringIO
import numpy as np
HERE=Path(__file__).resolve().parent

def prefix_inverses(g):
    inverse=[]
    for k,row in enumerate(g):
        dual=[sum(a*b for a,b in zip(line,row)) for line in inverse]
        pivot=row[k]-sum(a*b for a,b in zip(dual,row))
        assert pivot>0
        p=F(1,pivot)
        inverse=[[a+p*u*v for a,v in zip(line,dual)]+[-p*u] for line,u in zip(inverse,dual)]+[[-p*u for u in dual]+[p]]
        den=lcm(*(x.denominator for line in inverse for x in line))
        mat=np.array([[int(den*x) for x in line] for line in inverse],dtype=np.int64)
        assert np.array_equal(mat@np.array(g)[:k+1,:k+1],den*np.eye(k+1,dtype=int))
        yield den,mat

def enumerate_dual(g,cap,exe):
    box=isqrt(int(max(row[i] for i,row in enumerate(g))*cap))
    inp=[f'{len(g)} {cap.numerator} {cap.denominator} {box}']
    for d,m in prefix_inverses(g):
        inp.append(str(d)+' '+' '.join(map(str,m.ravel())))
    data=subprocess.run([exe],input='\n'.join(inp),text=True,capture_output=True,check=True).stdout
    return np.loadtxt(StringIO(data),dtype=np.int64,ndmin=2),d,m

def categories(x,d,m):
    dual=x@m
    groups={}
    for i,(num,rem) in enumerate(zip((x*dual).sum(axis=1),dual%d)):
        groups.setdefault((int(num),tuple(rem)),[]).append(i)
    return groups

def rotation(g,order):
    # Columns of a covector transform as z'=z-G e_i z_i/2.
    mat=np.eye(len(g),dtype=np.int64); scale=1
    for i in order:
        mat=2*mat-g[:,i:i+1]@mat[i:i+1,:]
        scale*=2
        while scale%2==0 and np.all(mat%2==0):
            mat//=2; scale//=2
    return mat,scale

def min_dot(x,y):
    # Bound all products and partial sums before using signed 64-bit arithmetic.
    bound=x.shape[1]*int(np.abs(x).max())*int(np.abs(y).max())
    assert bound<2**63
    return min(int((x[i:i+160]@y.T).min()) for i in range(0,len(x),160))

def scan(g,x,d,m,order):
    rot,s=rotation(g,np.asarray(order))
    assert np.array_equal(rot.T.astype(object)@m@rot,s*s*m.astype(object))
    a=x@m
    b=x@rot.T
    groups=categories(x,d,m)
    minima={}
    for (num,cls),ix in groups.items():
        dot=F(min_dot(a[ix],b[ix]),s*d)
        norm=F(num,d)
        minima[norm]=min(dot,minima.get(norm,dot))
    t=min(minima)
    # Threshold for unequal-norm, same-coset pairs (norm difference >= 2).
    # A pure vector in L has original squared norm >=4.
    return minima,t

def polar_bounds(g,x,d,m,charge,scale=10**10):
    # The specified pairing is the orthogonal polar factor of the rational P=N/scale.
    N=np.loadtxt(HERE/f'rotation-{charge}.txt',dtype=np.int64)
    n=len(g)
    obj=N.astype(object); D=d*scale**2
    resid=g.astype(object)@obj.T@m.astype(object)@obj-D*np.eye(n,dtype=object)
    squared=F(int(np.trace(resid@resid)),D**2)
    error=F(1,10000)
    assert 0<=squared<=error**2
    # For the carried norm, ||P-O|| <= ||P*P-I|| <= error.
    pair=m.astype(object)@obj
    a=x.astype(object)@pair
    assert max(abs(v) for v in a.flat)<2**63
    a=a.astype(np.int64)
    b=x
    groups=categories(x,d,m)
    vals={}
    for (num,cls),ix in groups.items():
        q=F(num,d)
        v=F(min_dot(a[ix],b[ix]),scale*d)
        vals[q]=min(v,vals.get(q,v))
    return vals,error

def main():
    grams=json.loads((HERE/'grams.json').read_text())
    with tempfile.TemporaryDirectory() as temp:
        exe=Path(temp)/'enumerate'
        subprocess.run(['cc','-O3','-std=c11',HERE/'enumerate.c','-o',exe],check=True)
        for charge in map(int,sys.argv[1:] or [22,23]):
            g=grams[str(charge)]
            cap={22:F(7,2),23:F(149,40)}[charge]
            x,d,m=enumerate_dual(g,cap,exe)
            g=np.array(g)
            minima,err=polar_bounds(g,x,d,m,charge)
            if charge==23:
                reflected,_=scan(g,x,d,m,list(range(charge)))
                assert reflected=={F(3):F(-81,32)}
                print('charge 23 basis reflections: <x,Oy> >= -81/32 at norm 3')
            t=min(minima)
            r={22:F(391,1000),23:F(7,15)}[charge]
            next_norm=F(int(cap*d)+1,d)
            assert r<=1-2/next_norm and r<=1-2/(t+1)
            assert all(q+r*(v-q*err)>2 for q,v in minima.items())
            assert min(np.diag(g))==4 and np.all(np.diag(g)%2==0) and t>2
            print(f'charge {charge}, {len(x)} dual vectors through {cap}')
            for q,v in sorted(minima.items()):
                print(f'  norm {q}, smallest rational inner product {v}')
            print(f'  polar error <= {err}, r={r}, achieved gap {2/(1-float(r)**2)**.5:.12f}')
if __name__=='__main__': main()
