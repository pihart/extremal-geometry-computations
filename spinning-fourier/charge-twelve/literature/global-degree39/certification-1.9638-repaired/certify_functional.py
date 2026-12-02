"""Proof-producing rational lower polynomial and all-spin-tail audit.
The rational coefficient file represents the exact rounded discovered functional.
A passing run proves gap < 9819/5000, conditional only on standard Fourier/Poisson lemma.
"""
from pathlib import Path
from fractions import Fraction as F
from math import comb
import json,time,hashlib
import sympy as S
p=Path(__file__).resolve().parent
from build_polynomial import build
R=build()
(p/'polynomial.json').write_text(json.dumps([[i,j,str(c)] for (i,j),c in R.items()]))
terms=[(i,j,c) for (i,j),c in R.items()]
assert R[0,0]>0

def atan_bounds(q,N):
 x=F(1,q); z=sum(((-1)**k*x**(2*k+1)/(2*k+1) for k in range(N)),F(0)); nxt=(-1)**N*x**(2*N+1)/(2*N+1)
 return min(z,z+nxt),max(z,z+nxt)
a=atan_bounds(5,160); b=atan_bounds(239,50)
raw=(16*a[0]-4*b[1],16*a[1]-4*b[0]); den=10**110
pi=(F(raw[0]*den//1,den),F(raw[1]*den//1+1,den))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):
 t=[x*y for x in a for y in b];return min(t),max(t)
def scale(a,c):return mul(a,(c,c))
def powi(a,k):
 assert a[0]>=0
 return a[0]**k,a[1]**k
D=10**80
u=S.Symbol('u')
report={'vacuum_positive':R[0,0]>0,'vacuum_value':str(R[0,0]),'target_gap':'9819/5000','spin_tail_starts':20,'coefficient_rounding_denominator':str(D),'finite':[]}
# R(s,y)=P(x,y) where s=x-y=4pi spin, y=4pi hbar.
# Tail: s=80pi+t, t>=0. Lower bounds for every monomial coefficient.
tail={}
for i,j,c in terms:
 for k in range(i+1):
  val=scale(powi(scale(pi,80),i-k),c*comb(i,k))
  tail[k,j]=add(tail.get((k,j),(F(0),F(0))),val)
neg=[(ij,float(v[0])) for ij,v in tail.items() if v[0]<0]
report['tail']={'all_coefficients_strictly_positive':all(v[0]>0 for v in tail.values()),'negative':neg,'count':len(tail),'smallest_coefficient_lower_float':float(min(v[0] for v in tail.values()))}
print('tail',report['tail'],flush=True)
assert not neg
def certify_spin(spin):
 start=time.monotonic();base=max(F(9819,5000),F(spin))
 shift=scale(pi,2*(base-spin));spinshift=scale(pi,4*spin)
 coeff=[(F(0),F(0)) for _ in range(40)]
 for i,j,c in terms:
  cc=scale(powi(spinshift,i),c)
  for k in range(j+1):
   val=scale(mul(cc,powi(shift,j-k)),comb(j,k))
   coeff[k]=add(coeff[k],val)
 lower=[int(v[0]*D//1) for v in coeff]
 q=S.Poly.from_list(list(reversed(lower)),gens=u)
 roots=q.count_roots(0,S.oo)
 return {'spin':spin,'constant_positive':lower[0]>0,'positive_real_roots':int(roots),'seconds':time.monotonic()-start,'lower_polynomial_integer_coefficients_ascending':list(map(str,lower))}

# Independent spin half-lines share immutable exact coefficients. Only the
# parent process writes reports; map preserves spin ordering.
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
with ProcessPoolExecutor(max_workers=4,mp_context=get_context('fork')) as pool:
 for entry in pool.map(certify_spin,[5,7]+[j for j in range(20) if j not in (5,7)]):
  report['finite'].append(entry)
  print({k:v for k,v in entry.items() if k!='lower_polynomial_integer_coefficients_ascending'},flush=True)
  (p/'certificate-progress.json').write_text(json.dumps(report,indent=2)+'\n')
report['finite'].sort(key=lambda entry:entry['spin'])
report['passed']=report['tail']['all_coefficients_strictly_positive'] and report['tail']['count']==820 and len(report['finite'])==20 and all(x['constant_positive'] and x['positive_real_roots']==0 for x in report['finite'])
report['source_hashes']={str(q.name):hashlib.sha256(q.read_bytes()).hexdigest() for q in [Path(__file__),p/'build_polynomial.py',p/'functional-1.9638.json']}
(p/'certificate.json').write_text(json.dumps(report,indent=2)+'\n')
print('PASS',report['passed'])
