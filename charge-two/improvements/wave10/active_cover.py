"""Maxima-specific finite type cover from bounded-index shortest-vector bases."""
from itertools import combinations,permutations,product
from math import factorial,gcd,isqrt,prod
from pathlib import Path
import hashlib,json,sys,time
import sympy as s
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'wave04'))
from pruning import saturated_pair,pairing


def minimum_cap(c):
    """Strict integer cap from Blichfeldt's gauge bound and pi>3."""
    if c<2:raise ValueError('c>=2 required')
    B=1
    while (3*B)**c<2**c*factorial(c+1):B+=1
    return B


def diagonal_factorizations(n,D):
    if n==1:
        yield (D,);return
    for a in range(1,D+1):
        if D%a==0:
            for rest in diagonal_factorizations(n-1,D//a):yield (a,)+rest


def row_hermite_matrices(n,D):
    """R=HNF(V.T).T under left ambient basis changes, NOT HNF(V)."""
    if n<1 or D<1:raise ValueError('positive dimension/index required')
    positions=[(j,i) for i in range(n) for j in range(i+1,n)]
    for diagonal in diagonal_factorizations(n,D):
        for values in product(*(range(diagonal[i]) for j,i in positions)):
            R=s.diag(*diagonal)
            for (j,i),a in zip(positions,values):R[j,i]=a
            yield R


def pairing_matrices(n,B):
    diagonal=[a for a in range(1-B,B) if a%2==0]
    positions=[(i,j) for i in range(n) for j in range(i,n)]
    for values in product(*(diagonal if i==j else range(1-B,B) for i,j in positions)):
        Q=s.zeros(n)
        for (i,j),a in zip(positions,values):Q[i,j]=Q[j,i]=a
        yield Q


def is_split(Q,c):
    return sum(mult*f.count_roots(0,s.oo) for f,mult in Q.charpoly().as_poly().sqf_list()[1])==c


def signed_basis_key(Q):
    """Finite signed permutations of the chosen shortest basis; factorial helper."""
    n=Q.rows;positions=[(i,j) for i in range(n) for j in range(i,n)]
    # Simultaneously negating all basis vectors does not change their Gram.
    return min((tuple(signs[i]*signs[j]*int(Q[p[i],p[j]]) for i,j in positions),p,signs)
               for p in permutations(range(n)) for signs in ((1,)+tail for tail in product((-1,1),repeat=n-1)))


def matrix_from_key(key,n):
    Q=s.zeros(n)
    for a,(i,j) in zip(key,((i,j) for i in range(n) for j in range(i,n))):Q[i,j]=Q[j,i]=a
    return Q


def primitive_saturated_columns(R):
    columns=[tuple(map(int,R[:,i])) for i in range(R.cols)]
    return all(gcd(*v)==1 for v in columns) and all(saturated_pair(a,b) for a,b in combinations(columns,2))


def active_vectors(R,D,C):
    """All possible shortest vectors when R's columns are shortest; sign pairs."""
    n=R.rows;out=[]
    for b in product(range(1-C,C),repeat=n):
        if not any(b) or next(a for a in b if a)<0:continue
        numerator=R*s.Matrix(b)
        if any(a%D for a in numerator):continue
        z=tuple(int(a/D) for a in numerator)
        # R lower triangular positive diagonal preserves first-nonzero sign.
        assert next(a for a in z if a)>0
        out.append(z)
    return out


def pairing_vectors(K,R,B):
    """Complete at-maximum list using bounded integral pairings with active R."""
    inverse=(R.T*K).inv();out=set();n=R.rows
    for w in product(range(1-B,B),repeat=n):
        if not any(w):continue
        z=inverse*s.Matrix(w)
        if any(not a.is_Integer for a in z):continue
        z=tuple(map(int,z))
        if next(a for a in z if a)<0:z=tuple(-a for a in z)
        out.add(z)
    return sorted(out)


def prune_against_active_basis(K,R,vectors,B,C):
    D=int(R.det());inverse=R.inv();basis=[tuple(map(int,R[:,i])) for i in range(R.cols)]
    out=[]
    for z in vectors:
        if gcd(*z)!=1 or abs(pairing(K.tolist(),z,z))>=B:continue
        if any(abs(a)>=C for a in D*inverse*s.Matrix(z)):continue
        if any(z!=v and z!=tuple(-a for a in v) and not saturated_pair(z,v) for v in basis):continue
        out.append(z)
    return out


def prepare_c2():
    started=time.monotonic();c=2;n=4;B=minimum_cap(c);C=B**c
    classes={};assignments=[];raw=0;det_pass=0
    for Q in pairing_matrices(n,B):
        raw+=1;det=int(Q.det())
        if det==0 or (-1)**c*det<=0:continue
        D=isqrt(abs(det))
        if D*D!=abs(det) or D>=C or not is_split(Q,c):continue
        det_pass+=1;key,p,signs=signed_basis_key(Q)
        P=s.zeros(n)
        for j,i in enumerate(p):P[i,j]=signs[j]
        canonical=matrix_from_key(key,n);assert P.T*Q*P==canonical
        if key not in classes:classes[key]=dict(Q=canonical,D=D,index=len(classes))
        assignments.append(dict(Q=[[int(a) for a in row] for row in Q.tolist()],
            pairing_class=classes[key]['index'],signed_permutation=[[int(a) for a in row] for row in P.tolist()]))
    hermite={D:list(row_hermite_matrices(n,D)) for D in range(1,C)}
    records=[];integral_records=0;column_rejected=0
    for item in classes.values():
        Q,D=item['Q'],item['D']
        for R in hermite[D]:
            K=R.inv().T*Q*R.inv()
            if any(not a.is_Integer for a in K) or any(K[i,i]%2 for i in range(n)):continue
            assert abs(K.det())==1 and is_split(K,c);integral_records+=1
            if not primitive_saturated_columns(R):column_rejected+=1;continue
            pairing_list=pairing_vectors(K,R,B)
            vectors=prune_against_active_basis(K,R,pairing_list,B,C)
            assert set(vectors)<=set(active_vectors(R,D,C))
            assert all(tuple(map(int,R[:,i])) in vectors for i in range(n))
            records.append(dict(pairing_class=item['index'],index=D,
                R=[[int(a) for a in row] for row in R.tolist()],
                K=[[int(a) for a in row] for row in K.tolist()],
                pairing_signpairs_before_pruning=len(pairing_list),
                active_vector_signpairs=[list(v) for v in vectors]))
    # Equal K alone is NOT a reason to discard distinct R-dependent covers.
    report=dict(status='COMPLETE_C2_ACTIVE_BASIS_TYPE_COVER',c=c,cap=B,cap_method='Blichfeldt gauge and pi>3',coefficient_bound_strict=C,
                raw_pairing_matrices=raw,accepted_pairing_matrices=det_pass,
                pairing_classes=[dict(Q=[[int(a) for a in row] for row in a['Q'].tolist()],index=a['D']) for a in classes.values()],
                pairing_assignments=assignments,hermite_counts={str(D):len(v) for D,v in hermite.items()},
                integral_even_records=integral_records,column_pruning_rejections=column_rejected,
                records=records,record_count=len(records),
                distinct_K=len({tuple(a for row in r['K'] for a in row) for r in records}),
                seconds=time.monotonic()-started,
                scope='complete maxima-specific type/vector cover for c2 under active-basis theorem; candidate solving not yet run')
    Path('evidence/wave10-active-cover-c2.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k not in ('records','pairing_assignments','pairing_classes')},indent=2))
    return report


if __name__=='__main__':prepare_c2()
