"""Independent exact checks of the newly typeset finite Golay data."""
from collections import Counter,deque
import json
from pathlib import Path
import os

if not __debug__:
 raise RuntimeError("Run without -O: exact checks require assertions.")
basis=[int(x,16) for x in '800ae3 8015c6 802b8c 805718 80ae30 815c60 82b8c0 857180 8ae300 95c600 ab8c00 d71800'.split()]
PA=[0,14,2,17,21,5,15,16,8,9,10,11,12,22,1,6,7,3,20,23,18,4,13,19]
PB=[23,22,11,15,17,9,19,13,20,5,16,2,21,7,18,3,10,4,14,6,8,12,1,0]
def perm(c,p): return sum(((c>>i)&1)<<p[i] for i in range(24))
code=[0]
for c in basis: code += [x^c for x in code]
assert len(set(code))==4096
cs=set(code)
assert Counter(c.bit_count() for c in code)=={0:1,8:759,12:2576,16:759,24:1}
for p in [PA,PB]:
 assert all(p[p[i]]==i for i in range(24))
 assert all(perm(c,p) in cs for c in basis)
def solutions(p):
 return {e for e in code if perm(e,p)==e and all(((e & c & perm(c,p)).bit_count()-(c & perm(c,p)).bit_count()//2)%2==0 for c in basis)}
sol=solutions(PA)
image={c^perm(c,PA) for c in code}
assert len(sol)==32 and len(image)==16
assert sol==image|{x^0xffffff for x in image}
assert not solutions(PB)
cyclic=list(range(1,23))+[0,23]
assert all(perm(c,cyclic) in cs for c in basis)
for weight in [0,8,12,16,24]:
 part={c for c in code if c.bit_count()==weight}
 seen={min(part)}; q=deque(seen)
 while q:
  c=q.popleft()
  for p in [PA,PB,cyclic]:
   d=perm(c,p)
   if d not in seen: seen.add(d);q.append(d)
 assert seen==part
expected=[[0,64,0,1920,48576,112,1072],[0,0,8448,28672,0,0,30464],[0,17920,31680,17920,0,16928,16928],[0,28672,8448,0,0,30464,0],[48576,1920,0,64,0,1072,112]]
models=[(list(range(24)),min(c for c in code if c.bit_count()==w)) for w in [0,8,12,16,24]]+[(PA,0),(PA,0xffffff)]
columns=[]
for p,neg in models:
 hist=Counter()
 for c in code:
  if c.bit_count()!=8: continue
  support=[i for i in range(24) if c>>i&1]
  for mask in range(256):
   if mask.bit_count()%2: continue
   x={i:1-2*((mask>>j)&1) for j,i in enumerate(support)}
   q=sum(x[i]*x.get(p[i],0)*(1-2*((neg>>p[i])&1)) for i in support)
   assert q%4==0
   hist[q//4]+=1
 assert all(v%2==0 for v in hist.values())
 columns.append([hist[s]//2 for s in range(-2,3)])
assert [[columns[j][i] for j in range(7)] for i in range(5)]==expected
result={'status':'PASS','checks':['4096-word code and weight enumerator','displayed involutions preserve code','2A parity solutions equal image plus all-one word','2B has no parity solutions','displayed generators transitive on each weight','all 35 norm-four table entries from exact sign sums']}
(Path(os.environ.get('GOLAY_OUTPUT_DIR', '.')) / 'golay-display-check.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result))
