"""Discover and verify local trace witnesses in the filtered rank-nine database."""
from fractions import Fraction as F
from pathlib import Path
import argparse
import importlib.util
import json
import math

DIM = 9
SPECIAL = {'0017:001746552','0019:030884313','0030:030301719'}
HERE = Path(__file__).resolve().parent

def matrix(v):
    a = [[0]*DIM for _ in range(DIM)]
    k = 0
    for i in range(DIM):
        for j in range(i,DIM):
            a[i][j] = a[j][i] = v[k]
            k += 1
    return a

def det_pd(a):
    """Product of the pivots via Bareiss; return zero for nonpositive pivot."""
    a = [row[:] for row in a]
    last = 1
    for k in range(DIM-1):
        pivot = a[k][k]
        if pivot <= 0:
            return 0
        for i in range(k+1,DIM):
            for j in range(i,DIM):
                a[i][j] = (pivot*a[i][j]-a[k][i]*a[k][j])//last
        last = pivot
    return max(0,a[-1][-1])

def det_ref(gram):
    scale = min(gram[i][i] for i in range(DIM))
    return F(4,scale)**DIM*det_pd(gram)

def det_witness(gram, terms, v):
    # If b_i=c_i/K, multiply B=P(1+v sum(b))-9 sum(b zz^T)
    # by scale*K*v.denominator to obtain an integer matrix.
    scale = min(gram[i][i] for i in range(DIM))
    weights = [F(w) for w,z in terms]
    K = math.lcm(*(b.denominator for b in weights))
    numerators = [int(w*K) for w in weights]
    if any(b < 0 for b in numerators):
        raise ValueError('negative weight')
    p = 4*(K*v.denominator+v.numerator*sum(numerators))
    n = scale*K*v.denominator
    b = [[p*x for x in row] for row in gram]
    for c,(_,z) in zip(numerators, terms):
        if len(z)!=DIM or not any(z) or not all(type(x) is int for x in z):
            raise ValueError('invalid integer vector')
        for i in range(DIM):
            for j in range(i,DIM):
                b[i][j] -= 9*scale*v.denominator*c*z[i]*z[j]
    return F(det_pd(b),n**DIM)

def verify_trace(data):
    totals = {}
    for case in data:
        gram = matrix(case['upper'])
        scale = case['scale']
        terms = [(F(w),z) for w,z in case['terms']]
        assert all(w > 0 and len(z) == DIM and any(z) and
                   all(type(x) is int for x in z) for w,z in terms)
        for i in range(DIM):
            for j in range(i,DIM):
                assert sum(w*z[i]*z[j] for w,z in terms) == F(4*gram[i][j],scale)
        totals[case['key']] = sum(w for w,z in terms)
    assert set(totals) == SPECIAL
    return totals


def verify(data):
    g = F(data['bound'])
    v = g*g/4
    cutoff = (4/g)**9
    assert g > 0 and cutoff**55 < 2**246 * 3**197
    keys = set()
    for case in data['forms']:
        key = case['key']
        assert key not in keys
        keys.add(key)
        a = matrix(case['upper'])
        assert 0 < det_ref(a) < cutoff
        if key in SPECIAL:
            continue
        assert det_witness(a,case['terms'],v) >= cutoff, key
    if data.get("residual",False):
        assert not SPECIAL & keys
    else:
        assert SPECIAL <= keys
    return len(keys)

def discover(gram, g):
    import numpy as np
    from scipy.linalg import eigh
    spec = importlib.util.spec_from_file_location('sphere',HERE/'continuation-rank9-trace.py')
    sphere = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(sphere)
    p = np.array(gram, dtype=float)*4/min(gram[i][i] for i in range(DIM))
    v = float(g*g/4)
    threshold = (4/g)**9
    Z = np.array(sphere.vectors(p,2.2))
    b = np.zeros(len(Z))
    M = p.copy()
    target = float(threshold)*1.00000001
    for _ in range(200):
        inv = np.linalg.inv(M)
        grad = v*np.sum(inv*p)-9*np.sum((Z@inv)*Z,axis=1)
        active = np.where(b>0)[0]
        j = np.argmax(grad)
        if len(active) and -np.min(grad[active]) > grad[j]:
            j = active[np.argmin(grad[active])]
        direction = 1 if grad[j]>0 else -1
        gain = abs(grad[j])
        if gain < 1e-9:
            break
        A = direction*(v*p-9*np.outer(Z[j],Z[j]))
        eig = eigh(A,M,eigvals_only=True)
        upper = 1e6 if min(eig)>=0 else -0.9999999/min(eig)
        if direction < 0:
            upper = min(upper,b[j])
        if np.sum(eig/(1+upper*eig)) > 0:
            step = upper
        else:
            lo,hi=0,upper
            for _ in range(45):
                mid=(lo+hi)/2
                if np.sum(eig/(1+mid*eig))>0:
                    lo=mid
                else: hi=mid
            step=lo
        b[j] = max(0,b[j]+direction*step)
        M += step*A
        if np.linalg.det(M) > target:
            for den in (10**5,10**8,10**12):
                terms = [[str(F(round(w*den),den)),list(map(int,Z[j]))]
                         for j,w in enumerate(b) if round(w*den) > 0]
                if det_witness(gram,terms,g*g/4) >= threshold:
                    return terms
    return None

def solve(path, out, bound, residual=False):
    g=F(bound)
    cutoff=(4/g)**9
    cases=[]
    failed=[]
    for line in path.read_text().splitlines():
        key,_,*values=line.split()
        upper=list(map(int,values))
        a=matrix(upper)
        if det_ref(a)>=cutoff:
            continue
        record={'key':key,'upper':upper}
        if key not in SPECIAL:
            terms=discover(a,g)
            if terms is None:
                failed.append([key,str(det_ref(a))])
                continue
            record['terms']=terms
        cases.append(record)
    data={'bound':str(g),'forms':sorted(cases,key=lambda x:x['key'])}
    if residual: data['residual']=True
    print('total under cutoff',len(cases)+len(failed),'failed',len(failed),'first 20',failed[:20],flush=True)
    if not failed:
        print('verified finite witness records:',verify(data))
        out.write_text(json.dumps(data,separators=(',',':'))+'\n')
    else:
        for k,d in failed: print(k,d)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',choices=['discover','verify','trace'])
    ap.add_argument('path',type=Path)
    ap.add_argument('--bound', default='47/25')
    ap.add_argument('--out', type=Path)
    ap.add_argument('--residual',action='store_true')
    options=ap.parse_args()
    if options.mode=='trace':
        print('trace weights',verify_trace(json.loads(options.path.read_text())))
    elif options.mode=='verify':
        print('PASS',verify(json.loads(options.path.read_text())))
    else:
        solve(options.path,options.out,options.bound,options.residual)
