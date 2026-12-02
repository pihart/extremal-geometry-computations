"""Independent standard-library polynomial reconstruction and Sturm replay.
No import of producer code or symbolic algebra package.
"""
from pathlib import Path
from fractions import Fraction as F
from math import comb,factorial,gcd
from functools import reduce
import json,hashlib,time,sys
p=Path(__file__).resolve().parents[2]; w=p/'literature/global-degree39/certification-1.9638-repaired'
raw=json.loads((w/'functional-1.9638.json').read_text());coeff=[(m,n,F(c)/(2*comb(m+5,5)*comb(n+5,5))) for (m,n),c in zip(raw['pairs'],raw['coefficients'])]
assert len(raw['pairs'])==len(raw['coefficients'])==len(coeff)==210
assert raw['pairs']==[[m,n] for m in range(40) for n in range(m) if (m+n)%2 and m+n<=39]
assert raw['K']==39 and raw['spin_tail']==20
R={}; vacuum=F(0)
for m,n,c in coeff:
 c=F(c);assert (m+n)%2==1 and m+n<=39
 vacuum+=2*c*comb(m+5,m)*comb(n+5,n)
 for a,b in [(m,n),(n,m)]:
  for i in range(a+1):
   for j in range(b+1):
    v=c*F((-1)**(i+j)*comb(a+5,a-i)*comb(b+5,b-j),factorial(i)*factorial(j))
    for k in range(i+1):R[k,i-k+j]=R.get((k,i-k+j),F(0))+v*comb(i,k)
R={k:v for k,v in R.items() if v}
stored={(i,j):F(c) for i,j,c in json.loads((w/'polynomial.json').read_text())}
assert R==stored and vacuum>0
print('PASS independent Laguerre expansion, odd Fourier degrees, positive vacuum',flush=True)
def trim(a):
 while a and not a[-1]:a.pop()
 return a
def primitive(a):
 trim(a)
 if a:
  g=reduce(gcd,map(abs,a));a=[x//g for x in a]
 return a
def remainder(a,b):
 a=a[:]; b=primitive(b[:]);lc=b[-1]
 while a and len(a)>=len(b):
  d=len(a)-len(b);v=a[-1];scale=abs(lc);sgn=1 if lc>0 else -1
  a=[scale*x for x in a]
  for i,x in enumerate(b):a[i+d]-=sgn*v*x
  a=primitive(a)
 return a
def variations(s):
 s=[x for x in s if x];return sum(a*b<0 for a,b in zip(s,s[1:]))
def sturm(q):
 q=primitive(q[:]); d=primitive([i*q[i] for i in range(1,len(q))]); seq=[q,d]
 while seq[-1]:
  r=remainder(seq[-2],seq[-1])
  if not r:break
  seq.append([-x for x in r])
 at0=[(a[0]>0)-(a[0]<0) for a in seq]; atinfty=[(a[-1]>0)-(a[-1]<0) for a in seq]
 return variations(at0)-variations(atinfty),len(seq)
certificate_path=w/(sys.argv[1] if len(sys.argv)>1 else 'certificate.json')
report=json.loads(certificate_path.read_text());target=F(report['target_gap'])
assert target==F(raw['gap'])==F(9819,5000) and report['passed']
assert set(report['source_hashes'])=={'certify_functional.py','build_polynomial.py','functional-1.9638.json'}
for filename,digest in report['source_hashes'].items():
 assert hashlib.sha256((w/filename).read_bytes()).hexdigest()==digest
assert report['spin_tail_starts']==20 and report['coefficient_rounding_denominator']==str(10**80)
if 'inherited_spins_2_to_19_sha256' in report:
 assert hashlib.sha256((w/'certificate.json').read_bytes()).hexdigest()==report['inherited_spins_2_to_19_sha256']
 report['finite']+=json.loads((w/'certificate.json').read_text())['finite'][2:]
assert [entry['spin'] for entry in report['finite']]==list(range(20))
assert all(len(entry['lower_polynomial_integer_coefficients_ascending'])==40 for entry in report['finite'])
checks=[];start=time.monotonic()
for rec in report['finite']:
 q=list(map(int,rec['lower_polynomial_integer_coefficients_ascending']));assert q[0]>0
 roots,count=sturm(q);assert roots==0,(rec['spin'],roots)
 checks.append({'spin':rec['spin'],'positive_roots':roots,'sturm_terms':count})
 print('spin',rec['spin'],'PASS',flush=True)
assert len(checks)==20 and report['tail']['all_coefficients_strictly_positive']
def atan(q,n):
 v=sum((F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(n)),F(0))
 z=v+F((-1)**n,(2*n+1)*q**(2*n+1))
 return min(v,z),max(v,z)
aa=atan(5,180);bb=atan(239,60);den=10**115
pi=(F((16*aa[0]-4*bb[1])*den//1,den),F((16*aa[1]-4*bb[0])*den//1+1,den))
def plus(a,b):return a[0]+b[0],a[1]+b[1]
def times(a,b):
 v=[a[i]*b[j] for i in range(2) for j in range(2)];return min(v),max(v)
def scaled(a,c):return times(a,(c,c))
def power(a,k):
 assert a[0]>=0
 return a[0]**k,a[1]**k
for rec in report['finite']:
 j=rec['spin'];base=max(target,F(j));shift=scaled(pi,2*(base-j));s=scaled(pi,4*j)
 coeffs=[(F(0),F(0)) for _ in range(40)]
 for (i,l),c in R.items():
  for k in range(l+1):coeffs[k]=plus(coeffs[k],scaled(times(power(s,i),power(shift,l-k)),c*comb(l,k)))
 assert all(F(int(q),10**80)<=v[0] for q,v in zip(rec['lower_polynomial_integer_coefficients_ascending'],coeffs))
tail={}
for (i,j),c in R.items():
 for k in range(i+1):tail[k,j]=plus(tail.get((k,j),(F(0),F(0))),scaled(power(scaled(pi,80),i-k),c*comb(i,k)))
assert len(tail)==820 and all(v[0]>0 for v in tail.values())
print('PASS independent coefficient enclosures and entire infinite-spin tail',flush=True)
out={'status':'PASS','target_gap':str(target),'scope':'Independent exact polynomial reconstruction, Fourier parity, vacuum sign, all 20 Sturm checks, coefficientwise lower-bound verification with a tighter independently calculated pi enclosure, and infinite-spin tail positivity.','finite':checks,'seconds':time.monotonic()-start,'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'certificate_sha256':hashlib.sha256(certificate_path.read_bytes()).hexdigest(),'candidate_sha256':hashlib.sha256((w/'functional-1.9638.json').read_bytes()).hexdigest(),'polynomial_sha256':hashlib.sha256((w/'polynomial.json').read_bytes()).hexdigest()}
Path(__file__).with_name('independent-repaired-replay-'+certificate_path.stem+'.json').write_text(json.dumps(out,indent=2)+'\n')
