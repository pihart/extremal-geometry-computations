"""Exact 48D signed-weighted-plane Schur follow-up (stdlib only).

Pass the pinned joint_fourier_plane_20261122/certificates.json. Its already
certified scalar and original plane/radial signs remain unchanged; replay that
parent separately if verifying the entire chain rather than its new delta.
"""
from fractions import Fraction as Q
from hashlib import sha1
from math import factorial, prod
from pathlib import Path
import json
import sys

GIT_BLOB='44879553832570a7361404829978e92574b838ff'
PRIOR=Q(34510710122965769,10**23)
CAP=Q(34507530298811410697,10**26)
ANGLE_ONLY=Q(34510689772694441820,10**26)
P0=Q(714402660417875271421,10**22)
Q0=Q(9999999999682294079721,10**22)
OLD_MODERN=Q(269770033143760319347039232282149976717539612884283261057646552534420696329539,
             781250000000181970763163104337968750000000000000000000000000000000000000000000000000)
LAM=Q(27,10**15)
R=Q(8,5)
SHAPE_ROOT=Q(887,8000)
def rise(a,k):
    return prod(a+j for j in range(k))
def zonal(n,j):
    """Coefficients of normalized G_{2j}^{n}(sqrt(x)) in x."""
    lam=Q(n-2,2)
    return [Q((-1)**(j-k)*2**(2*k)*factorial(2*j),factorial(j-k)*factorial(2*k))
            *rise(lam,j+k)/rise(2*lam,2*j) for k in range(j+1)]
def harmonics(n,p):
    p=list(p)
    c=[Q(0)]*len(p)
    for j in range(len(p)-1,-1,-1):
        z=zonal(n,j)
        c[j]=p[j]/z[j]
        for k in range(j+1):
            p[k]-=c[j]*z[k]
    assert all(x==0 for x in p)
    return c
def dot(v,w):
    return sum(x*y for x,y in zip(v,w))
def mat_solve(A,b):
    N=len(b); T=[list(r)+[s] for r,s in zip(A,b)]
    for i in range(N):
        j=next(k for k in range(i,N) if T[k][i])
        T[j],T[i]=T[i],T[j]
        a=T[i][i]; T[i]=[x/a for x in T[i]]
        for j in range(N):
            if j!=i:
                u=T[j][i]; T[j]=[x-u*y for x,y in zip(T[j],T[i])]
    return [x[-1] for x in T]
def check_spd(A):
    assert all(A[i][j]==A[j][i] for i in range(len(A)) for j in range(len(A)))
    B=[list(r) for r in A]
    for i in range(len(B)):
        a=B[i][i]
        assert a>0
        for j in range(i+1,len(B)):
            for k in range(i+1,len(B)):
                B[j][k]-=B[j][i]*B[i][k]/a
def check_plane_constants():
    assert R<2 and R**2<3
    # Algebraic log-derivative bound in the proof. Its final quadratic
    # 3/10 - 7y/10 + 27y^2 is positive by negative discriminant.
    assert Q(57,2)-Q(5,2)*Q(3,5)==27
    assert Q(7,10)**2-4*Q(3,10)*27<0
    assert sum(Q(3,2)**k/factorial(k) for k in range(4))>4
def upper(s):
    return Q(5**24,factorial(24))*(P0+s)/Q0

def check(path):
    raw=Path(path).read_bytes()
    assert sha1(f'blob {len(raw)}'.encode()+bytes([0])+raw).hexdigest()==GIT_BLOB
    src=json.loads(raw)['48']
    assert src['n']==48 and Q(src['tau'])==40 and Q(src['radius'])==R
    assert not Q(src['gap']) and not Q(src['target'])
    assert src['powers']==[6,9,12,15]
    assert Q(src['upper'])==PRIOR
    d=list(map(Q,src['d']))
    assert sum(d)==P0
    assert sum(x*(-1)**j for j,x in enumerate(d))==Q0>0
    z=list(map(Q,src['z']))
    A=[[list(map(Q,r)) for r in aj] for aj in src['A']]
    assert len(A)==11 and all(len(a)==4 and all(len(r)==4 for r in a) for a in A)
    f=[Q(0)]*8+[Q(1,4),Q(-5,4),Q(1)]
    assert sum(f)==0
    c=harmonics(48,f)
    assert c[0]==Q(-47,339361136640)
    assert c[0]==sum(f[k]*rise(Q(1,2),k)/rise(Q(24),k) for k in range(11))
    Aprime=[]
    for a,cj in zip(A,c):
        check_spd(a)
        B=[list(r) for r in a]
        B[3][3]-=LAM*cj
        check_spd(B)
        Aprime.append(B)
    B=Aprime[0]
    assert B[3][3]-A[0][3][3]==Q(141,37706792960000000000000000)

    r=SHAPE_ROOT
    ell=[r*r,-2*r-r*r,1+2*r,Q(-1)]
    bz,be=mat_solve(B,z),mat_solve(B,ell)
    gamma=dot(ell,bz)/dot(ell,be)
    assert gamma>0
    zz=[x-gamma*y for x,y in zip(z,ell)]
    s=dot(zz,mat_solve(B,zz))
    s_ang=dot(z,bz)
    s_parent=dot(z,mat_solve(A[0],z))
    assert 0<s<s_ang<s_parent
    new=upper(s); old=upper(s_parent)
    assert upper(s_ang)<=ANGLE_ONLY<old<=PRIOR
    assert new<=CAP<old<=PRIOR<OLD_MODERN
    assert 0<CAP-new<Q(1,10**26)
    assert CAP*100>PRIOR*99 # explicitly not a 1% improvement
    assert CAP*100>OLD_MODERN*99
    return {'dimension':48,'bound':str(CAP),'angular_only':str(ANGLE_ONLY),
            'prior':str(PRIOR),'proof':'signed weighted-plane Schur and radial moment'}

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==2
    check_plane_constants()
    print(json.dumps(check(sys.argv[1]),indent=2))
