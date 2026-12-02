"""Exact change to canonical free ambient Gram coordinates."""
from pathlib import Path
import sys
import sympy as s
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'wave18'))
from system import build_flat_system


def ambient_coordinates(system):
    variables=system['variables'];positions=system['positions'];G=system['G'];n=G.rows
    P=s.Matrix([[s.diff(G[i,j],v) for v in variables] for i,j in positions])
    assert P.rank()==len(variables)
    annihilator=s.Matrix.hstack(*P.T.nullspace()).T
    Q=s.Matrix.hstack(*annihilator.nullspace())
    _,pivots=P.T.rref();change=P[list(pivots),:].inv()*Q[list(pivots),:]
    assert P*change==Q and change.det()!=0
    new=s.symbols(f'z0:{Q.cols}');entries=Q*s.Matrix(new);H=s.zeros(n)
    for (i,j),a in zip(positions,entries):H[i,j]=H[j,i]=a
    F=H*system['K'].inv()*H-system['K'];polys=[s.expand(F[i,j]) for i,j in positions]
    result=dict(system)
    result.update(variables=new,G=H,P=Q,polynomials=polys,jacobian=s.Matrix(polys).jacobian(new),
                  coordinate_change=change,coordinate_method='canonical ambient nullspace')
    return result


def build_ambient_system(K,group):return ambient_coordinates(build_flat_system(K,group))
