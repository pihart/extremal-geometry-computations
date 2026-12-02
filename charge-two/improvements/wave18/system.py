"""Compatibility systems on arbitrary exact active-basis equal-length flats."""
import sympy as s


def build_flat_system(K,group):
    K=s.Matrix(K);R=s.Matrix(group['R']);n=K.rows
    if n<4 or n%2 or K.cols!=n or K!=K.T or abs(K.det())!=1 or any(not a.is_Integer for a in K) or any(K[i,i]%2 for i in range(n)):
        raise ValueError('even unimodular symmetric K required')
    if sum(mult*f.count_roots(0,s.oo) for f,mult in K.charpoly().as_poly().sqf_list()[1])!=n//2:raise ValueError('split signature required')
    if R.shape!=(n,n) or R.det()<=0 or any(not a.is_Integer for a in R):raise ValueError('positive-index integral active basis required')
    pairs=[(i,j) for i in range(n) for j in range(i+1,n)];q=1+len(pairs)
    rows=[[s.Rational(a) for a in row] for row in group['rows']]
    if any(len(row)!=q for row in rows):raise ValueError('invalid flat width')
    L=s.Matrix(rows) if rows else s.zeros(0,q)
    if L.rank()!=len(rows):raise ValueError('independent flat rows required')
    null=L.nullspace()
    if not null:raise ValueError('zero metric subspace')
    P=s.Matrix.hstack(*null);variables=s.symbols(f'y0:{P.cols}');coords=P*s.Matrix(variables)
    M=s.eye(n)*coords[0]
    for (i,j),a in zip(pairs,coords[1:]):M[i,j]=M[j,i]=a
    G=R.inv().T*M*R.inv();F=G*K.inv()*G-K
    positions=[(i,j) for i in range(n) for j in range(i,n)]
    polynomials=[s.expand(F[i,j]) for i,j in positions]
    return dict(K=K,R=R,n=n,d=(n//2)**2,m=len(positions),r=P.cols,variables=variables,G=G,
                P=P,positions=positions,polynomials=polynomials,jacobian=s.Matrix(polynomials).jacobian(variables),flat_rank=len(rows))
