"""Static check of the two-loop term  -(1/(64 pi G)) int E^{ab}_{kl} Delta^-1 TR(E^{ab})^{kl}  (coefficient of G^3 m_a^2 m_b^2 / r^3).
Hand computation in three dimensions (docs/fokker_3pn.md section 12): with A_ij = d_i h d_j h, A = A_kk, C = h Delta h (contact term),
   E:Delta^-1 TR E = (1/16) A_ij D^-1 A_ij + (15/32) A D^-1 A + (15/8) A D^-1 C + (13/8) C D^-1 C,
whose (ab)(ab) part gives  [-192 pi - 960 pi + 3840 pi - 3328 pi] = -640 pi,  i.e. the term equals +10.
The script prints the engine value and the part without contact terms, -(4/pi)[(J(ab|ab)+J(ab|ba))/8 + (15/8) J_tr] = 18."""
import sympy as sp
import feyn as F, feyn2 as F2, kite as KT, g2
from feyn import w, I, dd, CD, sdot
W=0; ext=['va','vb','aa','ab']
a1=F.Leg('a','k1',W); b1=F.Leg('b','q1',W); a2=F.Leg('a','k2',W); b2=F.Leg('b','q2',W)
S1=F2.source(a1,b1,W); S2=F2.source(a2,b2,W)
num=F2.contract(S1,S2,W)
# momenta: k1 = k, k2 = p - k, q1 = -q, q2 = q - p; propagator -1/l^2 with l = k1 + q1 = k - q
def lin(x): return {'k1':[(1,'k')],'k2':[(1,'p'),(-1,'k')],'q1':[(-1,'q')],'q2':[(1,'q'),(-1,'p')]}.get(x,[(1,x)])
sub={}
for s_ in num.free_symbols:
    n=str(s_)
    if '.' in n:
        x,y=n.split('.'); val=0
        for c1,u in lin(x):
            for c2,v in lin(y): val+=c1*c2*(F2.p2 if (u,v)==('p','p') else sdot(u,v))
        sub[s_]=val
Is=sp.symbols('I1:6')
sub.update({sp.Symbol('I_k1'):Is[0],sp.Symbol('I_q1'):Is[1],sp.Symbol('I_k2'):Is[2],sp.Symbol('I_q2'):Is[3]})
integrand=sp.expand(num.subs(sub,simultaneous=True))*(-Is[4])
res=F2.loop2(integrand,ext,Is)                                  # {(n, structure): coefficient}: (p2)^(d+n) pi^d/(2 pi)^(2d)
assert all(st==1 for (n,st) in res), 'static term should have no vector structure'
new=0
for (n,st),coef in res.items():
    mu=-(n+dd); al=2*mu-dd; f=2**(al+dd)*sp.pi**(dd/2)*sp.gamma((al+dd)/2)/sp.gamma(-al/2)   # (p2)^(-mu) -> r^al/f(al)
    assert sp.simplify(al.subs(dd,3)+3)==0
    new+=-(4/sp.pi)*sp.pi**dd/(2*sp.pi)**(2*dd)*coef/f
new=sp.N(new.subs(CD,1/(dd-1)).subs(dd,3+sp.Rational(1,10**30)),40)
# reference
Dk=F2.D; p2=F2.p2
def J(N):
    P=sp.Poly(sp.expand(N),*Dk,p2); tot=0
    for mon,c in P.terms(): tot+=c*KT.kite(*[1-n for n in mon[:5]])
    fj=lambda al_: 2**(al_+KT.d)*sp.pi**(KT.d/2)*sp.gamma((al_+KT.d)/2)/sp.gamma(-al_/2)
    return sp.N((-(4*sp.pi)**4/(4*sp.pi)**KT.d/fj(6-3*KT.d)*tot).subs(KT.d,3+sp.Rational(1,10**30)),40)
kq=(Dk[0]+Dk[1]-Dk[4])/2; kp=(Dk[0]+p2-Dk[2])/2; qp=(Dk[1]+p2-Dk[3])/2
Jabab=J((p2-Dk[0]-Dk[2])*(p2-Dk[1]-Dk[3])/4); Jabba=J((Dk[1]+Dk[2]-Dk[4]-p2)*(Dk[0]+Dk[3]-Dk[4]-p2)/4)
Jtr=J((-kq)*(qp-p2-kq+kp))
ref=-(4/sp.pi)*((Jabab+Jabba)/8+sp.Rational(15,8)*Jtr)
print('J(ab|ab)/pi =',sp.N(Jabab/sp.pi,20),' J(ab|ba)/pi =',sp.N(Jabba/sp.pi,20),' J_tr/pi =',sp.N(Jtr/sp.pi,20))
print('two-loop term, coefficient of G^3 m_a^2 m_b^2/r^3:  engine',sp.N(new,25),'   (hand value 10);   part without contact terms',sp.N(ref,25),'  (18)')
