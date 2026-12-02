"""Generic exact transverse-system construction and nonsingular-locus saturation.
Root extraction deliberately raises on unsupported non-radical solutions.
This module does not implement the outer all-type/all-support enumeration.
"""
from itertools import combinations
import sympy as s

def build_system(K,support):
 K=s.Matrix(K);n=K.rows
 if n<4 or n%2 or K.cols!=n or K!=K.T or K.det()==0:raise ValueError('even n>=4, symmetric nonsingular K required')
 if any(not x.is_Integer for x in K):raise ValueError('integral K required')
 if abs(K.det())!=1 or any(K[i,i]%2 for i in range(n)):raise ValueError('even unimodular K required')
 if sum(mult*factor.count_roots(0,s.oo) for factor,mult in K.charpoly().as_poly().sqf_list()[1])!=n//2:raise ValueError('split signature required')
 d=(n//2)**2;m=n*(n+1)//2;r=m-d
 if len(support)!=d+1 or any(len(z)!=n or not any(z) for z in support):raise ValueError('d+1 nonzero integral vectors required')
 if any(not s.sympify(t).is_Integer for z in support for t in z):raise ValueError('integral support required')
 positions=[(i,j) for i in range(n) for j in range(i,n)]
 x=s.symbols(f'g0:{m}');G=s.zeros(n)
 for a,(i,j) in zip(x,positions):G[i,j]=G[j,i]=a
 v0=s.Matrix(support[0]);eq=[s.expand((s.Matrix(z).T*G*s.Matrix(z))[0]-(v0.T*G*v0)[0]) for z in support[1:]]
 L,_=s.linear_eq_to_matrix(eq,x)
 if L.rank()!=d:raise ValueError('support lacks required ambient affine rank')
 P=s.Matrix.hstack(*L.nullspace());assert P.cols==r
 y=s.symbols(f'y0:{r}');Gp=G.subs(dict(zip(x,P*s.Matrix(y))))
 F=Gp*K.inv()*Gp-K;polys=[s.expand(F[i,j]) for i,j in positions]
 return dict(n=n,d=d,m=m,r=r,K=K,support=support,positions=positions,P=P,variables=y,G=Gp,polynomials=polys,jacobian=s.Matrix(polys).jacobian(y))

def saturate(system,rows=None):
 """rows=None covers ALL real full-rank roots via squared maximal minors.
 A specified rows tuple covers only its one minor branch.
 """
 y=system['variables'];r=system['r'];J=system['jacobian']
 raw=s.groebner(system['polynomials'],*y,order='lex',domain=s.QQ)
 if list(raw)==[1]:return dict(basis=raw,guard=s.Integer(1),raw_zero_dimensional=False,minor_count=0)
 rowsets=[tuple(rows)] if rows is not None else combinations(range(system['m']),r)
 remainders=set();minor_count=0
 for I in rowsets:
  if len(I)!=r or len(set(I))!=r or any(i<0 or i>=system['m'] for i in I):raise ValueError('invalid maximal-minor rows')
  D=s.expand(J[list(I),:].det(method='domain-ge'));minor_count+=1
  D=raw.reduce(D)[1]
  if D!=0 and -D not in remainders:remainders.add(D)
 # Squaring keeps exactly the union of nonzero-minor loci over REAL roots.
 guard=raw.reduce(s.expand(sum(D**2 for D in remainders)))[1]
 if guard==0:return dict(basis=s.groebner([1],*y,domain=s.QQ),guard=guard,raw_zero_dimensional=raw.is_zero_dimensional,minor_count=minor_count)
 u=s.Symbol('_inverse_guard')
 sat=s.groebner(list(raw)+[u*guard-1],u,*y,order='lex',domain=s.QQ)
 projected=[p.as_expr() for p in sat.polys if not p.as_expr().has(u)]
 basis=s.groebner(projected,*y,order='lex',domain=s.QQ)
 if list(basis)!=[1] and not basis.is_zero_dimensional:raise RuntimeError('saturation failed zero-dimensional check')
 return dict(basis=basis,guard=guard,raw_zero_dimensional=raw.is_zero_dimensional,minor_count=minor_count)

def radical_roots(system,saturation):
 """Exact algebraic expressions, or explicit failure; never a numeric fallback.
 Sympy strict=True rejects cases it cannot solve completely in radicals.
 """
 if list(saturation['basis'])==[1]:return []
 roots=s.solve_poly_system(list(saturation['basis']),*system['variables'],strict=True)
 if roots is None:raise RuntimeError('solver did not return a certified complete radical list')
 for root in roots:
  sub=dict(zip(system['variables'],root))
  if any(s.simplify(f.subs(sub))!=0 for f in system['polynomials']):raise RuntimeError('root substitution failed')
  if s.simplify(saturation['guard'].subs(sub))==0:raise RuntimeError('singular root leaked through guard')
 return roots
