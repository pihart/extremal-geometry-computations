"""Replay selected rational witnesses and compare unrounded endpoints with Arb."""
import hashlib,json,sys
from fractions import Fraction as Q
from pathlib import Path
from math import factorial
from flint import arb,fmpq,ctx
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D/'search'))
from weighted_verify import verify as weighted_verify
from rigorous import compute
from reciprocal_fit import check
import shortest as S
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ar(v):return arb(fmpq(str(Q(v))))
def decimalup(x,places):
    k=int((x*10**places).upper().ceil().unique_fmpz())
    d=10**places
    return f'{k//d}.{k%d:0{places}d}'
def enclosed(x):
    d=10**26
    return [str(Q(int((x*d).lower().floor().unique_fmpz()),d)),str(Q(int((x*d).upper().ceil().unique_fmpz()),d))]
def replay():
    assert __debug__
    base=S.H/'MANIFEST.json'
    assert sha(base)=='c757fa3830618af1d0ea1c19762f0bd54c0bbfe4c4aae866006989bcccea191d'
    for name,digest in json.loads(base.read_bytes()).items():assert sha(S.H/name)==digest,name
    for name,digest in json.loads((D/'source-hashes.json').read_bytes()).items():assert sha(D/name)==digest,name
    ctx.prec=768
    records={}; rows={}
    density={r['dimension']:Q(r['proof_upper_rational']) for r in json.loads((D/'sources/register.json').read_bytes())['dimensions']}
    low={14:'16.61',15:'17.425',19:'20.77',20:'21.59',21:'22.49'}
    for n in [*low,*range(28,49,2)]:
        path=D/'certificates'/f'rank{n}.json';w=json.loads(path.read_bytes())
        assert w['n']==n
        C=Q(w['C']);N=2**n-1
        if n in low:
            if 'k' in w:
                h,delta=compute(w)
                assert h==list(map(Q,w['heights'])) and delta==Q(w['margin'])
            else:_,delta=weighted_verify(w)
            margin=delta/(2*N)
            old=ar(low[n]); exact=low[n]
        else:
            margin=check(w);assert margin==Q(w['margin'])
            U=density[n]
            old=8*(ar(U)*factorial(n//2)).root(n//2)
            exact=f'8*({n//2}!*{U})^(2/{n})'
        assert old>ar(C) and margin>0
        record=dict(old_cutoff_exact=exact,old_C_interval=enclosed(old),new_C=str(C),gain_C_interval=enclosed(old-ar(C)),normalized_margin=str(margin),witness_sha256=sha(path))
        records[str(n)]=record
        scale=8*arb.pi()**2 if n in low else 4*arb.pi()
        a,b=(old**2/scale,ar(C)**2/scale) if n in low else (old/scale,ar(C)/scale)
        record.update(table1_old_interval=enclosed(a),table1_new_interval=enclosed(b),table1_outward_4dp=[decimalup(a,4),decimalup(b,4)])
        if n==14:
            record['M7_interval']=enclosed(ar(C)/(4*arb.pi()))
        print(n,float(old),float(C),f'{float(margin):.12g}',*record['table1_outward_4dp'],flush=True)
    (D/'results.json').write_text(json.dumps(records,indent=2)+'\n')
if __name__=='__main__':replay()
