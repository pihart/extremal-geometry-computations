"""Recover spatial numerators prior to dual and perfection payments."""
from fractions import Fraction as Q
from math import factorial
import shortest as S
from polynomial_tools import laguerre
def parent(n):
    a=n//2
    def rho(U,tau):return Q(U)*factorial(a)*(8/tau)**a
    if n in (38,42,48):
        w=S.read(S.D/'sources/joint_fourier_plane_20261122/certificates.json')[str(n)]
        tau=Q(w['tau'])
        U=w['upper'] if n!=48 else Q(34507530298811410697,10**26)
        return w,rho(U,tau)
    if n in (36,44):
        w=S.read(S.H/'p'/('pd36b.json' if n==36 else 'dfx44a.json'))
        if n==44:return w,rho(S.read(S.H/'p/BOUNDS.json')['44']['upper'],Q(w['tau']))
        from independent_compact import compact_data
        p,q=laguerre(n,w['d'])
        origin=compact_data(w)[0]
        debit=S.read(S.D/'sources/universal_refinements_20261122/certificates.json')['36']['density_debit']
        return w,Q(str((p(0)+origin)/q(0)))-rho(debit,Q(w['tau']))
    assert n in (40,46)
    d=S.H/'p/baseline'
    filename=S.read(d/'BOUNDS.json')[str(n)]['certificate']
    w=S.read(d/filename.replace('-rigorous3',''))
    raw=S.read(d/filename)
    saving=Q(S.read(S.D/'sources/dual_mass_angular_energy_38_48_20261122/certificates.json')[str(n)]['witness']['origin_saving'])
    if n==46:saving+=Q(S.read(S.H/'evidence/origin-46.json')['saving'])
    return w,Q(raw['rho'])-saving/Q(raw['q0'])
