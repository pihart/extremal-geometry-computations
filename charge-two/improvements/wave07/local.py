"""Exact compatible-family local maximality from the complete shortest shell."""
from itertools import combinations
from pathlib import Path
import sys
import sympy as s
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'wave06'))
from shortest import shortest_shell
from ordered_field import RealField


def positive_balance(A,field):
    """Full-dimensional zero interior; return a verified all-positive balance.

    A's columns are derivative covectors in the selected number field.
    Enumeration is finite but can be combinatorially expensive.
    """
    A=s.Matrix(A).applyfunc(field.norm);d,N=A.shape
    rank=field.rank(A)
    result=dict(interior=False,rank=rank,weights=None,bases_checked=0)
    if d==0 or rank<d or N<d+1: return result
    M=A.col_join(s.ones(1,N));r=d+1
    if field.rank(M)!=r: return result
    b=s.zeros(r,1);b[-1]=1
    weights=[s.Integer(0)]*N
    for indices in combinations(range(N),r):
        result['bases_checked']+=1
        solution=field.solve_square(M[:,indices],b)
        if solution is None or any(field.sign(w)<0 for w in solution): continue
        for i,w in zip(indices,solution): weights[i]=field.add(weights[i],w)
        if all(field.sign(w)>0 for w in weights):
            total=field.norm(sum(weights))
            weights=[field.div(w,total) for w in weights]
            if any(field.norm(v)!=0 for v in A*s.Matrix(weights)):
                raise RuntimeError('balance equation failed')
            if field.norm(sum(weights)-1)!=0:
                raise RuntimeError('weight normalization failed')
            result.update(interior=True,weights=weights)
            return result
    return result


def classify_local(G,K,point):
    """Compute full shell and classify local maximality on G K^-1 G=K."""
    G=s.Matrix(G);K=s.Matrix(K);n=G.rows
    if n<4 or n%2 or G.cols!=n or K.shape!=(n,n) or K!=K.T:
        raise ValueError('even dimension >=4 and symmetric K required')
    if any(not a.is_Integer for a in K) or abs(K.det())!=1 or any(K[i,i]%2 for i in range(n)):
        raise ValueError('even integral unimodular K required')
    positives=sum(mult*f.count_roots(0,s.oo) for f,mult in K.charpoly().as_poly().sqf_list()[1])
    if positives!=n//2: raise ValueError('split signature required')
    field=RealField(point)
    Gf=G.applyfunc(field.convert);Ki=K.inv()
    if any(field.norm(v)!=0 for v in Gf*Ki*Gf-K):
        raise ValueError('metric is not compatible with K')
    shell=shortest_shell(G,point) # validates SPD, then obtains every active vector
    positions=[(i,j) for i in range(n) for j in range(i,n)]
    ambient=[]
    for i,j in positions:
        H=s.zeros(n);H[i,j]=H[j,i]=1;ambient.append(H)
    columns=[]
    for H in ambient:
        derivative=H*Ki*Gf+Gf*Ki*H
        columns.append(s.Matrix([field.norm(derivative[i,j]) for i,j in positions]))
    tangent_coordinates=field.nullspace(s.Matrix.hstack(*columns))
    d=(n//2)**2
    if len(tangent_coordinates)!=d:
        raise RuntimeError('compatible tangent dimension mismatch')
    tangent=[]
    for v in tangent_coordinates:
        H=s.zeros(n)
        for coefficient,E in zip(v,ambient): H+=coefficient*E
        H=H.applyfunc(field.norm)
        if any(field.norm(a)!=0 for a in H*Ki*Gf+Gf*Ki*H):
            raise RuntimeError('tangent certificate failed')
        tangent.append(H)
    # Either sign gives the same quadratic derivative.
    signpairs=[z for z in shell.vectors if next(a for a in z if a)>0]
    covectors=s.Matrix(d,len(signpairs),lambda i,j:
                       field.norm((s.Matrix(signpairs[j]).T*tangent[i]*s.Matrix(signpairs[j]))[0]))
    balance=positive_balance(covectors,field)
    return dict(local_maximum=balance['interior'],strict=balance['interior'],
                shell=shell,field=field,tangent=tangent,signpairs=signpairs,
                covectors=covectors,balance=balance)
