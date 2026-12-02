"""Merge equal-length kernels under a supplied finite set of exact K-isometries."""
from itertools import permutations,product
from pathlib import Path
import hashlib,json,time
import sympy as s


def equal_length_rows(support):
    n=len(support[0]);positions=[(i,j) for i in range(n) for j in range(i,n)]
    def row(z):return [z[i]*z[j]*(1 if i==j else 2) for i,j in positions]
    base=row(support[0])
    return s.Matrix([[a-b for a,b in zip(row(z),base)] for z in support[1:]])


def kernel_key(support):
    R,pivots=equal_length_rows(support).rref()
    return tuple(tuple(R[i,j] for j in range(R.cols)) for i in range(len(pivots)))


def signed_permutation_isometries(K):
    """Small-dimensional regression helper, factorial cost; not needed generically."""
    K=s.Matrix(K);n=K.rows;result=[]
    for permutation in permutations(range(n)):
        for signs in product((-1,1),repeat=n):
            U=s.zeros(n)
            for j,i in enumerate(permutation):U[i,j]=signs[j]
            if U.T*K*U==K:result.append(U)
    return result


def group_supports(K,supports,isometries):
    K=s.Matrix(K);n=K.rows;d=(n//2)**2
    if not isometries:raise ValueError('at least one explicit isometry required')
    for U in isometries:
        if U.shape!=(n,n) or any(not a.is_Integer for a in U) or abs(U.det())!=1 or U.T*K*U!=K:
            raise ValueError('invalid integral K-isometry')
    groups=[];lookup={};assignments=[];rank_skips=[]
    for source_index,S in enumerate(supports):
        if len(S)!=d+1 or any(len(z)!=n for z in S):raise ValueError('invalid support dimensions')
        if any(not any(z) or any(not s.sympify(a).is_Integer for a in z) for z in S):
            raise ValueError('nonzero integral support vectors required')
        if len(kernel_key(S))<d:
            rank_skips.append(source_index);continue
        options=[]
        for U in isometries:
            transformed=[tuple(U*s.Matrix(z)) for z in S]
            options.append((kernel_key(transformed),transformed,U))
        key,transformed,U=min(options,key=lambda option:option[0])
        if key not in lookup:
            lookup[key]=len(groups)
            groups.append(dict(support=transformed,source_indices=[]))
        index=lookup[key];groups[index]['source_indices'].append(source_index)
        # A merge is based on exact rowspace equality, not only a hash.
        if kernel_key(groups[index]['support'])!=key:raise RuntimeError('kernel merge failed')
        assignments.append(dict(source_index=source_index,group=index,
                                vector_isometry=[[int(a) for a in row] for row in U.tolist()]))
    return groups,assignments,rank_skips


def prepare_c2():
    started=time.monotonic();path=Path('evidence/wave04-support-orbits-c2.json')
    raw=path.read_bytes();source=json.loads(raw)
    supports=[entry['support'] for entry in source['representatives']]+source['unmerged_supports']
    K=s.Matrix([[0,0,0,1],[0,0,-1,0],[0,-1,0,0],[1,0,0,0]])
    isometries=signed_permutation_isometries(K)
    groups,assignments,skips=group_supports(K,supports,isometries)
    def ints(value):
        if isinstance(value,(list,tuple)):return [ints(v) for v in value]
        if isinstance(value,dict):return {k:ints(v) for k,v in value.items()}
        if isinstance(value,s.Integer):return int(value)
        return value
    report=ints(dict(status='VERIFIED_LINEAR_KERNEL_GROUPS',K=K.tolist(),
                     source_sha256=hashlib.sha256(raw).hexdigest(),
                     source_raw_cliques=source['raw_cliques'],input_supports=len(supports),
                     explicit_isometries=len(isometries),groups=groups,assignments=assignments,
                     rank_skips=skips,group_count=len(groups),seconds=time.monotonic()-started,
                     scope='one fixed K chart; prior generating-support reductions inherited from wave04'))
    Path('evidence/wave09-groups-c2.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k not in ('groups','assignments','rank_skips')},indent=2))
    return report


if __name__=='__main__':prepare_c2()
