"""Complete exact integral isometry of algebraic positive metric/form pairs.

Independent real embeddings are joined explicitly. Finite column enumeration
returns a verified integral witness or exhausts the possibilities.
"""
from pathlib import Path
import sys
import sympy as s
for wave in ('wave05','wave06','wave07'):
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/wave))
from algebraic import solve_finite
from shortest import OrderedEmbedding,exact_ldl
from ordered_field import RealField


class JointEmbedding:
    def __init__(self,left,right):
        self.left,self.right=RealField(left),RealField(right)
        self.u,self.v=s.Dummy('left_root'),s.Dummy('right_root')
        equations=[self.left.modulus.as_expr().subs(self.left.t,self.u),
                   self.right.modulus.as_expr().subs(self.right.t,self.v)]
        rep=solve_finite(equations,(self.u,self.v))
        def inside(point,variable,interval):
            a,b=interval
            return point.sign(variable-a)==0 if a==b else (
                point.sign(variable-a)>0 and point.sign(b-variable)>0)
        selected=[p for p in rep.real_points()
                  if inside(p,self.u,self.left.point.interval)
                  and inside(p,self.v,self.right.point.interval)]
        if len(selected)!=1:
            raise RuntimeError('source intervals did not select one joint real point')
        self.field=RealField(selected[0])

    def convert_left(self,value):
        return self.field.convert(self.left.convert(value).subs(self.left.t,self.u))

    def convert_right(self,value):
        return self.field.convert(self.right.convert(value).subs(self.right.t,self.v))


def compare_values(left,left_point,right,right_point):
    joint=JointEmbedding(left_point,right_point)
    return joint.field.sign(joint.convert_left(left)-joint.convert_right(right))


def bounded_vectors(G,cap,point):
    """Every integer z with z^T G z <= cap, INCLUDING zero and boundary."""
    field=OrderedEmbedding(point)
    G,L,D=exact_ldl(G,field)
    if field.sign(cap)<0: return [],0
    n=G.rows;z=[0]*n;vectors=[];nodes=0
    def visit(i,tail):
        nonlocal nodes
        if i<0:
            vectors.append(tuple(z));return
        center=s.cancel(-sum(L[j,i]*z[j] for j in range(i+1,n)))
        middle=field.floor(center)
        for start,step in ((middle,-1),(middle+1,1)):
            k=start
            while True:
                newtail=s.cancel(tail+D[i]*(k-center)**2);nodes+=1
                if field.sign(newtail-cap)>0: break
                z[i]=k;visit(i-1,newtail);k+=step
        z[i]=0
    visit(n-1,s.Integer(0))
    if len(vectors)!=len(set(vectors)): raise RuntimeError('duplicate bounded vector')
    return vectors,nodes


def integral_isometry(G,K,left_point,H,L,right_point):
    """Return U with U.T G U=H and U.T K U=L, or a complete negative answer."""
    G,H,K,L=map(s.Matrix,(G,H,K,L));n=G.rows
    if n==0 or any(M.shape!=(n,n) for M in (G,H,K,L)):
        raise ValueError('equal nonempty square dimensions required')
    for B in (K,L):
        if B!=B.T or B.det()==0 or any(not a.is_Integer for a in B):
            raise ValueError('symmetric nonsingular integral bilinear forms required')
    joint=JointEmbedding(left_point,right_point);F=joint.field
    G=G.applyfunc(joint.convert_left);H=H.applyfunc(joint.convert_right)
    exact_ldl(G,OrderedEmbedding(F.point));exact_ldl(H,OrderedEmbedding(F.point))
    result=dict(equivalent=False,witness=None,column_counts=[],enumeration_nodes=0,
                backtrack_nodes=0,joint_field_degree=F.modulus.degree())
    if F.norm(G.det()-H.det())!=0 or K.det()!=L.det(): return result
    columns=[]
    for j in range(n):
        vectors,nodes=bounded_vectors(G,H[j,j],F.point)
        result['enumeration_nodes']+=nodes
        allowed=[]
        for z in vectors:
            v=s.Matrix(z)
            if ((v.T*K*v)[0]==L[j,j] and
                F.norm((v.T*G*v)[0]-H[j,j])==0):
                allowed.append(v)
        columns.append(allowed)
    result['column_counts']=[len(v) for v in columns]
    if any(not v for v in columns): return result
    order=sorted(range(n),key=lambda j:len(columns[j]));chosen={}
    def search(depth):
        result['backtrack_nodes']+=1
        if depth==n:
            U=s.Matrix.hstack(*(chosen[j] for j in range(n)))
            if abs(U.det())!=1: return None
            if U.T*K*U!=L or any(F.norm(v)!=0 for v in U.T*G*U-H):
                raise RuntimeError('isometry witness validation failed')
            return U
        j=order[depth]
        for v in columns[j]:
            if any((w.T*K*v)[0]!=L[i,j] or F.norm((w.T*G*v)[0]-H[i,j])!=0
                   for i,w in chosen.items()): continue
            chosen[j]=v
            found=search(depth+1)
            if found is not None: return found
            del chosen[j]
        return None
    witness=search(0)
    result.update(equivalent=witness is not None,witness=witness)
    return result


def deduplicate(candidates):
    """Candidates contain G,K,point. Return representative indices and witnesses.

    A witness for input i maps its representative's pair to input i's pair.
    Input coverage/local validity are caller responsibilities.
    """
    representatives=[];assignments=[]
    for i,candidate in enumerate(candidates):
        for representative in representatives:
            source=candidates[representative]
            result=integral_isometry(source['G'],source['K'],source['point'],
                                     candidate['G'],candidate['K'],candidate['point'])
            if result['equivalent']:
                assignments.append(dict(representative=representative,witness=result['witness']))
                break
        else:
            representatives.append(i)
            assignments.append(dict(representative=i,witness=s.eye(s.Matrix(candidate['G']).rows)))
    return dict(representatives=representatives,assignments=assignments)
