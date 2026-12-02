"""Exact bound for the rank-nine simplex trace domain P_S."""
from fractions import Fraction as Q


def root_floor(x,n,den=10000):
    lo,hi=0,den
    while (Q(hi,den))**n<=x:
        hi*=2
    while hi-lo>1:
        mid=(lo+hi)//2
        if Q(mid,den)**n<=x:
            lo=mid
        else:
            hi=mid
    return Q(lo,den)


def log_upper(x):
    # log x = 2 atanh((x-1)/(x+1)); here x>=1.
    assert x>=1
    z=(x-1)/(x+1)
    return 2*(sum(z**(2*i+1)/(2*i+1) for i in range(9))+z**19/(19*(1-z*z)))


def check(g,step=Q(1,500)):
    D=Q(9,10)*(2/g)**9
    qmax=Q(9,5)/g**2
    lo=Q(1,9)
    worst=Q(-100)
    while lo<qmax:
        hi=min(qmax,lo+step)
        U=9-1/hi
        Umin=8*root_floor(lo/D,8)
        rmax=hi*(9-Umin)-1
        if Umin<=U and rmax>=0:
            # lambda >= L would force tr A^-1 >= 1/lambda +
            # 7*(lambda/(D/lo))^(1/7), increasing beyond (D/lo)^(1/8).
            r=Q(0)
            logdet=log_upper(D/lo)
            while r<=rmax:
                rend=min(rmax,r+Q(1,200))
                U=9-(1+r)/hi
                L=Q(2)
                while (L**8<D/lo or Q(1)/L+7*root_floor(L*lo/D,7)<=U):
                    L+=Q(1,10)
                # This coarser rational lower bound on log L suffices to
                # check the endpoint of the tangent majorant.
                z=(L-1)/(L+1)
                loglo=2*sum(z**(2*i+1)/(2*i+1) for i in range(5))
                K=Q(1)
                while (1+K)*loglo+K/L+1-K<L:
                    K+=Q(1,10)
                bound=8*(1-K)+(1+K)*logdet+K*U+10*hi+10*L*rend
                worst=max(worst,bound)
                r+=Q(1,200)
        lo=hi
    return worst


if __name__=='__main__':
    import sys
    for x in sys.argv[1:] or ['1.84']:
        w=check(Q(x))
        if Q(x)==Q(46,25):
            assert w<Q('17.964')
        print(x,float(w), 'PASS' if w<18 else 'inconclusive')
