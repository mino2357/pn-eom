"""O(G^3) sector m_a^2 m_b^2 in momentum space (docs/fokker_3pn.md section 12): static (2PN) term.
   L = V4(a,a,b,b) - (1/(64 pi G)) [ 2 (E^aa, E^bb) + (S^ab, S^ab) ],   S^ab = E^ab + 32 pi G (M^a + M^b),   (X,Y) = int X_kl box^-1 TR(Y)^kl.
Expected: the static coefficient of the 2PN Fokker Lagrangian (sims/three_body/fokker_L.py), 3 * G^3 m_a^2 m_b^2 / r^3.
(The value 19/4 of the Lagrangian in the literature refers to a form in which acceleration terms have been removed with
 double-zero terms; static coefficients depend on that choice.)"""
import sys, itertools, sympy as sp
import feyn as F, feyn2 as F2, kite as KT
from feyn import w, I, dd, CD, sdot
W=0; ext=['va','vb','aa','ab']; Is=sp.symbols('I1:6'); p2=F2.p2
a1=F.Leg('a','k1',W); a2=F.Leg('a','k2',W); b1=F.Leg('b','q1',W); b2=F.Leg('b','q2',W)
def finish(integrand,pref):
    """two-loop integral and Fourier transform of a static term; returns the coefficient of 1/r^3 at d -> 3"""
    res=F2.loop2(integrand,ext,Is); tot=0
    for (n,st),coef in res.items():
        assert st==1
        mu=-(n+dd); al=2*mu-dd; f=2**(al+dd)*sp.pi**(dd/2)*sp.gamma((al+dd)/2)/sp.gamma(-al/2)
        assert sp.simplify(al.subs(dd,3)+3)==0, al
        tot+=pref*sp.pi**dd/(2*sp.pi)**(2*dd)*coef/f
    return sp.N(tot.subs(CD,1/(dd-1)).subs(dd,3+sp.Rational(1,10**30)),40)
parts={}
# two-loop term (E^ab, E^ab)
Sab1=F2.source(a1,b1,W); Sab2=F2.source(a2,b2,W)
parts['(E^ab,E^ab)']=finish(F2.route(F2.contract(Sab1,Sab2,W),Is)*(-Is[4]),-4/sp.pi)
# chain 2 (E^aa, E^bb): E^aa = (1/2) * sum over the six orderings
Saa=F2.source(a1,a2,W); Sbb=F2.source(b1,b2,W)
parts['2(E^aa,E^bb)']=finish(F2.route(F2.contract(Saa,Sbb,W),Is)*(-1/p2)/4,-(1/(64*sp.pi))*2*256)
# quartic vertex: assignments of (a,a,b,b) to the slots (A1,A2,B,C)
V4=0
for pat in set(itertools.permutations('aabb')):
    la=iter([a1,a2]); lb=iter([b1,b2]); legs=[next(la) if c=='a' else next(lb) for c in pat]
    V4+=F2.quartic(*legs,W)
parts['V4']=finish(F2.route(V4,Is),sp.Rational(256,32)/sp.pi)
# world-line sources: M^b induced by the potential of a (momentum k2), M^a induced by the potential of b (momentum q2)
Mb=F2.wl_source(a2,'b',W); Ma=F2.wl_source(b2,'a',W)
#   -(1/(64 pi G)) * 2 * 32 pi G (E^ab, M^a + M^b):  legs (-4)^2 from E^ab and (-4) from M
parts['(E^ab,M^b)']=finish(F2.route(F2.contract(Sab1,Mb,W),Is)*(-Is[4]),-(1/(64*sp.pi))*2*32*sp.pi*(-64))
parts['(E^ab,M^a)']=finish(F2.route(F2.contract(Sab1,Ma,W),Is)*(-Is[4]),-(1/(64*sp.pi))*2*32*sp.pi*(-64))
#   -(1/(64 pi G)) * (32 pi G)^2 * 2 (M^a, M^b): M^a with the b-potential q1, M^b with the a-potential k2, propagator momentum q - k
Ma1=F2.wl_source(b1,'a',W)
parts['(M^a,M^b)']=finish(F2.route(F2.contract(Ma1,Mb,W),Is)*(-Is[4]),-(1/(64*sp.pi))*(32*sp.pi)**2*2*16)
tot=0
for k_,v in parts.items():
    print(f'{k_:14s} {sp.N(v,22)}'); tot+=v
print('sum =',sp.N(tot,22),'   static coefficient of the 2PN Fokker Lagrangian: 3')
