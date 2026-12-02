"""Compare the unavoidable reciprocal mass from multiples of one shortest pair."""
import json
from fractions import Fraction as Q
from pathlib import Path
from math import factorial
import sys
from flint import ctx, arb, fmpq, arb_poly
D=Path(__file__).resolve().parent
import os
H=Path(os.getenv('BM_HIGH',str(D.parent/'narain-bm-search/campaign/cache/narain-bm-high'))).resolve()
sys.path.insert(0,str(H/'p'))
from polynomial_tools import laguerre,sign_half
def read(p):return json.loads(p.read_bytes())
def ar(q):return arb(fmpq(str(q)))
def examine(n,C=None):
    ctx.prec=768
    d=H/('p3' if n==32 else ('p' if n<=30 else 'p/baseline'))
    r=read(d/'BOUNDS.json')[str(n)]
    w=read(d/r['certificate'].replace('-rigorous3',''))
    assert w['n']==n
    tau=Q(w['tau'])
    q=laguerre(n,w['d'])[1]
    a=n//2
    Ua=Q(read(D/'sources/angular_kernel_followup_20261122/certificates.json')[str(n)]['upper'])
    U=next(Q(r['proof_upper_rational']) for r in read(D/'sources/register.json')['dimensions'] if r['dimension']==n)
    old=8*(ar(U)*factorial(a)).root(a)
    C=ar(C) if C else old
    # tau-normalized parent spatial receipt, before extremality-based deductions.
    cost=ar(Ua*factorial(a))*(8/C)**a-1
    qp=arb_poly([arb(x/q(0)) for x in q.coeffs()])
    scale=C*C/ar(tau)
    mass=sum(2*qp(j*j*scale)*(-j*j*scale/2).exp() for j in range(1,9))
    assert sign_half(-q,0)['pass_sign']==False and sign_half(q,0)['pass_sign']
    return old,mass,cost,mass-cost
if __name__=='__main__':
    for n in (28,30,32,34):
        old,m,b,d=examine(n)
        print(n,old.str(20),m.str(15),b.str(15),d.str(15),flush=True)
