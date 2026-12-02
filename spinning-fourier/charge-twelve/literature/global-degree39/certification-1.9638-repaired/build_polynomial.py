from pathlib import Path
from fractions import Fraction as F
from math import comb,factorial
import json

def build(r=None):
 p=Path(__file__).resolve().parent
 if r is None:r=json.loads((p/'functional-1.9638.json').read_text())
 pairs=r['pairs'];assert r['status']==0 and r['K']==39
 assert pairs==[[m,n] for m in range(40) for n in range(m) if (m+n)%2 and m+n<=39]
 a=list(map(F,r['coefficients']));assert len(a)==len(pairs)==210 and sum(a)==1
 L=[[F((-1)**k*comb(n+5,n-k),factorial(k)*comb(n+5,5)) for k in range(n+1)] for n in range(40)]
 P={}
 for (m,n),c in zip(pairs,a):
  for r in range(m+1):
   for s in range(n+1):
    t=c*L[m][r]*L[n][s]/2;P[r,s]=P.get((r,s),F(0))+t;P[s,r]=P.get((s,r),F(0))+t
 R={}
 for (r,s),c in P.items():
  for k in range(r+1):R[k,r+s-k]=R.get((k,r+s-k),F(0))+c*comb(r,k)
 return {ij:c for ij,c in R.items() if c}
