"""Fit an odd Fourier function using a reciprocal count price and marked parity caps."""
import json,sys
from pathlib import Path
from math import factorial,comb
from fractions import Fraction as Q
import numpy as np
from scipy.optimize import linprog
from scipy.special import eval_genlaguerre,binom
from flint import ctx,arb,fmpq
import os
OUT = Path(__file__).resolve().parent
sys.path.insert(0,os.environ.get("BM_REMAINING",str(OUT.parent/"remaining")))
import shortest as S
from polynomial_tools import signed_uppers,sign_half,laguerre
sys.path.insert(0,str(S.D/'search'))
from tail_rows import tail_rows
from importlib import import_module
budget_rows=import_module('continuation-wide').budget_rows
from verify import laguerre_sum
from flint import fmpq_poly

def setup(n,C,res,modern=False,joint=False):
    assert n in range(25,48,2) and (not modern or n in (37,39,47))
    ctx.prec=768
    dr=S.H/('p2' if n==31 else ('p' if n<=30 else 'p/baseline'))
    row=S.read(dr/'BOUNDS.json')[str(n)]
    w=S.read(dr/row['certificate'].replace('-rigorous3',''))
    assert w['n']==n
    plane=modern and n in (37,39)
    if plane:
        w=S.read(S.D/'sources/joint_fourier_plane_20261122/certificates.json')[str(n)]
        assert Q(w['gap'])==0 and Q(w['target'])==0
    assert n==w['n']
    q=laguerre(n,w['d'])[1]; assert sign_half(q,C*C/Q(w['tau']))['pass_sign'] and q(0)>0
    tau=Q(w['tau']); a=n//2;N=2**n-1
    if plane or n<=35:
        Ua=Q(w['upper']) if modern else Q(S.read(S.D/'sources/angular_kernel_followup_20261122/certificates.json')[str(n)]['upper'])
        # Round the allowance upward. The exponent and gamma argument are half integral.
        upper=S.ar(Ua)*arb(fmpq(n+2,2)).gamma()*S.ar(8/C)**arb(fmpq(n,2))-1
        unit=10**45
        cost=Q(int((upper*unit).upper().ceil().unique_fmpz()),unit)
    else:
        raw=S.read(dr/row['certificate'])
        assert raw['n']==n and raw['q0']==str(q(0))
        unit=10**45
        rho=Q(raw['rho'])
        if modern and n==47:
            debit=Q(S.read(S.H/'evidence/origin-47.json')['saving'])
            rho-=debit/Q(str(q(0)))
        upper=S.ar(rho)*S.ar(tau/C)**arb(fmpq(n,2))-1
        cost=Q(int((upper*unit).upper().ceil().unique_fmpz()),unit)
    assert cost>0
    E,rows=budget_rows(n,Q(1,5),12,True)
    grid=sorted(set(E)|{1+Q(i,res) for i in range(5*res+1)})
    from bisect import bisect_left
    idx=np.array([bisect_left(E,r)-1 for r in grid[1:]])
    assert all(i>=0 and (i>=len(E)-1 or E[i]<=l<r<=E[i+1]) for l,r,i in zip(grid,grid[1:],idx))
    qprices=[max(Q(0),-Q(x,10**20)) for x in signed_uppers(-2*N*q/q(0),grid,C*C/tau,10**20)]
    if joint:
        proof=S.read(dr/row['certificate'])
        heights=S.read(dr/proof['height_file'])
        radius=Q(9,4)
        if plane:
            radius=Q(w['radius'])
        else:
            assert Q(heights['grid'][-1])==radius
        mult=w.get('primitive_multiples',1)
        # Keep a lower rational enclosure of the positive spatial scale.
        scale=S.ar(2*N)*(S.ar(tau/C)**arb(fmpq(n,2)))/arb(q(0))
        unit=10**45
        scale=Q(int((scale*unit).lower().floor().unique_fmpz()),unit)
        assert scale>0
        spatial=signed_uppers(laguerre(n,w['d'])[0],grid,tau,unit)
        for i,(left,right,u) in enumerate(zip(grid,grid[1:],spatial)):
            if left>radius and not any(left<=j*j*radius and right>=j*j for j in range(2,mult+1)):
                qprices[i]+=max(Q(0),-Q(u,unit)*scale)
    return grid,idx,rows,qprices,cost

def check(w,inp=None):
    n=w['n'];C=Q(w['C']);N=2**n-1
    grid,idx,rows,prices,cost=inp or setup(n,C,w['res'],w.get('modern',False),w.get('joint',False))
    p=fmpq_poly([fmpq(str(x)) for x in laguerre_sum(list(map(Q,w['weights'])),Q(n-2,2))])

    q=Q(w['price']);assert q>=0
    unit=10**55
    up=signed_uppers(p,grid,C,unit)
    # Subtract a broad odd Gaussian to cover the LP residual on remote bins.
    a=w.get('width',4)
    assert a==4
    repair=Q(0)
    for j,u,v,l,r in zip(idx,up,prices,grid,grid[1:]):
        diff=Q(u,unit)-q*v
        if j>=len(rows[0]) and diff>0:
            pay=(-S.ar(C*r/(2*a))).exp()-2**n*(-S.ar(a*C*l/2)).exp()
            assert pay>0
            repair=max(repair,Q(int((S.ar(diff)/pay*10**35).upper().ceil().unique_fmpz()),10**35))
    assert S.ar(C*(a-Q(1,a)))>n*arb(a).log()
    if not sign_half(-p,C*grid[-1])['pass_sign']:
        from flint import arb_poly
        left=S.ar(C*grid[-1]); rate=S.ar(Q(a-1,2*a))
        assert (left*S.ar((a-Q(1,a))/2)).exp()>2*2**n
        deriv=2*a*p.derivative()-(a-1)*p
        roots=deriv.complex_roots()
        assert sum(k for _,k in roots)==deriv.degree()
        pp=arb_poly([arb(x) for x in p.coeffs()])
        points=[left]+[z.real for z,k in roots if z.imag.contains(0) and not z.real<left]
        repair=max(repair,Q(max(0,*(int((2*pp(t)*(-t*rate).exp()*10**35).upper().ceil().unique_fmpz()) for t in points)),10**35))
    if 'repair' in w: assert Q(w['repair'])==repair
    w['repair']=str(repair)
    h=[Q(0)]*len(rows[0])
    prefix_cost=Q(0)
    extras=[]
    if w.get('prefix'):
        from prefix_fit import prefixes
        valid=dict(prefixes(n))
        for end,price in w['prefix']:
            end,price=Q(end),Q(price)
            assert price>=0
            prefix_cost+=price*valid[end]
            extras.append((end,price))
    for j,v,pv,r in zip(idx,up,prices,grid[1:]):
        diff=Q(v,unit)-q*pv-sum(b for end,b in extras if r<=end)
        if j<len(h):h[j]=max(h[j],diff)
        
    for i in reversed(range(len(h)-1)):h[i]=max(h[i],h[i+1])
    budget=q*cost+prefix_cost+max(sum(x*y for x,y in zip(r,h)) for r in rows)
    margin=(-Q(str(p(0)))-repair*(2**n-1))/(2*N)-budget
    assert margin>0,('margin',float(margin))
    return margin

def fit(n,C,deg,res,svd=False,modern=False,joint=False,gaussian=False):
    C=Q(C);N=2**n-1
    inp=setup(n,C,res,modern,joint)
    grid,idx,rows,prices,cost=inp; nh=len(rows[0])
    e=np.array(grid,float); m=(deg+1)//2; orders=np.arange(1,deg+1,2);a=n/2-1
    scale=(2*N/binom(orders+a,orders))**.5
    x=(float(C)*np.linspace(e[:-1],e[1:],6).T).ravel()[:,None]
    base=eval_genlaguerre(orders,a,x)*np.exp(-x/2)*scale
    price=np.repeat([float(p/cost) for p in prices],6)
    h=np.eye(nh+1)[np.repeat(idx,6),:nh]
    A=np.column_stack((base,-price,-h,np.zeros(len(x))))
    tail=tail_rows(orders,a,scale,float(C)*e[-1],max(5*deg+2*n,float(C)*e[-1]+40),.5)
    tail/=np.max(abs(tail),axis=1)[:,None]
    B=np.column_stack((tail,np.zeros((len(tail),nh+2))))
    B2=np.column_stack((np.zeros((len(rows),m+1)),rows,-np.ones(len(rows))))
    mono=np.column_stack((np.zeros((nh-1,m+1)),np.diff(np.eye(nh),axis=0),np.zeros(nh-1)))
    # Relative negative safety in unpriced bins, vanishing in the remote tail.
    eps=1e-6*np.exp(-np.maximum(0,x[:,0]-2*float(C))*.19)
    mat=np.vstack((A,B,B2,mono));rhs=np.r_[-eps,np.full(len(B),-1e-8),np.zeros(len(B2)+len(mono))]
    sc=np.maximum(1e-30,np.max(abs(mat),axis=0)); eq=np.r_[binom(orders+a,orders)*scale/(2*N),np.zeros(nh+2)]/sc
    obj=np.r_[np.zeros(m),1,np.zeros(nh),1]/sc
    if svd:
        from scipy.linalg import svd as decompose
        basis=mat[:len(A)+len(B),:m]
        _,sigma,vt=decompose(basis/np.max(abs(basis),axis=1)[:,None],full_matrices=False)
        T=vt.T/sigma
        mat[:,:m]=mat[:,:m]@T
        origin=(binom(orders+a,orders)*scale/(2*N))@T
        mag=np.maximum(1e-50,np.max(abs(mat),axis=1))
        mat/=mag[:,None]
        rhs=np.r_[np.full(len(A),-1e-10),np.full(len(B),-1e-9),np.zeros(len(B2)+len(mono))]
        sc=np.maximum(1e-24,np.max(abs(mat),axis=0))
        eq=np.r_[origin,np.zeros(nh+2)]/sc
        obj=np.r_[np.zeros(m),1,np.zeros(nh),1]/sc
    if gaussian:
        width=4
        pay=(np.exp(-float(C)*e[1:]/(2*width))-2**n*np.exp(-width*float(C)*e[:-1]/2))*(2*N)/(2**n-1)
        pay[idx<nh]=0
        column=np.r_[-np.repeat(pay,6),np.zeros(len(mat)-len(A))]
        if svd:column/=mag
        mat=np.column_stack([mat,column])
        sc=np.r_[sc,max(np.max(abs(column)),1e-20)]
        obj=np.r_[obj,1/sc[-1]]
        eq=np.r_[eq,0]
    sol=linprog(obj,A_ub=mat/sc,b_ub=rhs,A_eq=[eq],b_eq=[-1],bounds=[(None,None)]*m+[(0,None)]*(nh+2+int(gaussian)),options={'threads':1,'small_matrix_value':1e-12,'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    print(n,C,deg,res,sol.message,sol.fun,flush=True)
    if sol.success and sol.fun<1:
        v=sol.x/sc
        w=dict(n=n,C=str(C),res=res,modern=modern,joint=joint,weights=list(map(str,(T@v[:m] if svd else v[:m])*scale)),price=str(Q(str(v[m]))/cost))
        path=OUT/f'recip-{n}-{float(C)}-{deg}-{res}{"-svd" if svd else ""}{"-modern" if modern else ""}{"-joint" if joint else ""}.json'
        try:w['margin']=str(check(w,inp))
        except AssertionError as err:print('unverified',err,flush=True)
        path.write_text(json.dumps(w,indent=2))
        if 'margin' in w:print('PASS',float(Q(w['margin'])),flush=True)
if __name__=='__main__':fit(int(sys.argv[1]),sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),len(sys.argv)>5,len(sys.argv)>6 and sys.argv[6]=='modern',len(sys.argv)>7)
