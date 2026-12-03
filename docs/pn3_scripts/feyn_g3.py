"""O(G^3) sector m_a^2 m_b^2 in momentum space (docs/fokker_3pn.md section 12), eq. (12.2):
   L = V4(a,a,b,b) - (1/(64 pi G)) [ 2 (E^aa, E^bb) + (S^ab, S^ab) ],   S^ab = E^ab + 32 pi G (M^a + M^b),
   (X, Y) = int X_kl box^-1 TR(Y)^kl,   box^-1 = Delta^-1 + d_t^2 Delta^-2  ->  (X,Y) = int X D^-1 TR Y - int (d_t X) D^-2 TR (d_t Y).
W = 0: static term (2PN).   W = 2: 3PN terms (velocities squared, accelerations).
The computation is done sector by sector: only the external vectors listed in `sector` are kept (the others are set to zero from the start).
The sectors overlap (e.g. the v_a^2 terms are contained in "va,aa" and in "va,vb"), which is used as a check by g3_22.py.
Every diagram is evaluated at d = 3 + j*delta (j = 1, 2, 3) so that double and simple poles can be separated from the finite part afterwards.
Usage: python3 feyn_g3.py W sector out.pkl        sector: comma-separated subset of va,vb,aa,ab"""
import sys, itertools, pickle, time, sympy as sp
import feyn as F
W=int(sys.argv[1]); SECTOR=sys.argv[2].split(','); F.set_active(SECTOR)
import feyn2 as F2, kite as KT, g2
from feyn import w, I, dd, CD, sdot
ext=[x for x in ('va','vb','aa','ab') if x in SECTOR]; Is=sp.symbols('I1:6'); p2=F2.p2
jets={k:v for k,v in {'va':g2.A[1],'aa':g2.A[2],'vb':g2.B[1],'ab':g2.B[2]}.items() if k in SECTOR}
DELTA=sp.Rational(1,10**30); DELTAS=(DELTA,2*DELTA,3*DELTA); PREC=130
a1=F.Leg('a','k1',W); a2=F.Leg('a','k2',W); b1=F.Leg('b','q1',W); b2=F.Leg('b','q2',W)
Sh=F2.Shifted
def tadd(S,T): return (S[0]+T[0],S[1]+T[1])
def tscale(S,c): return ([(c*cc,P,Q) for cc,P,Q in S[0]],c*S[1])
def pair(X,Xdot,Y,Ydot,prop,prop2):
    """integrand of (X,Y): static propagator -1/l^2 and the correction -(d_t X)(d_t Y)/l^4"""
    out=F2.contract(X,Y,W)*(-prop)
    if W>=2: out+=-F2.contract(Xdot,Ydot,W)*prop2
    return F2.route(F.trunc(out,W),Is)
t0=time.time(); parts={}
Sab1=F2.source(a1,b1,W); Sab2=F2.source(a2,b2,W)
Sab1d=tadd(F2.source(Sh(a1,1),b1,W),F2.source(a1,Sh(b1,1),W)) if W>=2 else None
Sab2d=tadd(F2.source(Sh(a2,1),b2,W),F2.source(a2,Sh(b2,1),W)) if W>=2 else None
parts['(E^ab,E^ab)']=(pair(Sab1,Sab1d,Sab2,Sab2d,Is[4],Is[4]**2),-4/sp.pi)
Saa=F2.source(a1,a2,W); Sbb=F2.source(b1,b2,W)
Saad=tadd(F2.source(Sh(a1,1),a2,W),F2.source(a1,Sh(a2,1),W)) if W>=2 else None
Sbbd=tadd(F2.source(Sh(b1,1),b2,W),F2.source(b1,Sh(b2,1),W)) if W>=2 else None
parts['2(E^aa,E^bb)']=(pair(Saa,Saad,Sbb,Sbbd,1/p2,1/p2**2)/4,-(1/(64*sp.pi))*2*256)
V4=0
for pat in set(itertools.permutations('aabb')):
    la=iter([a1,a2]); lb=iter([b1,b2]); legs=[next(la) if c=='a' else next(lb) for c in pat]
    V4+=F2.quartic(*legs,W)
parts['V4']=(F2.route(V4,Is),sp.Rational(256,32)/sp.pi)
def wl(leg,P,dmom):
    """world-line source and its time derivative (the delta function of the world-line acts as a leg with the unused momentum name)"""
    M=F2.wl_source(leg,P,W)
    Md=tadd(F2.wl_source(Sh(leg,1),P,W),tscale(M,-I*w*sdot(dmom,'v'+P))) if W>=2 else None
    return M,Md
Mb,Mbd=wl(a2,'b','q2'); Ma,Mad=wl(b2,'a','k2'); Ma1,Ma1d=wl(b1,'a','k1')
parts['(E^ab,M^b)']=(pair(Sab1,Sab1d,Mb,Mbd,Is[4],Is[4]**2),-(1/(64*sp.pi))*2*32*sp.pi*(-64))
parts['(E^ab,M^a)']=(pair(Sab1,Sab1d,Ma,Mad,Is[4],Is[4]**2),-(1/(64*sp.pi))*2*32*sp.pi*(-64))
parts['(M^a,M^b)']=(pair(Ma1,Ma1d,Mb,Mbd,Is[4],Is[4]**2),-(1/(64*sp.pi))*(32*sp.pi)**2*2*16)
print(SECTOR,'integrands built %.0fs'%(time.time()-t0),{k:len(sp.Add.make_args(v[0])) for k,v in parts.items()},flush=True)
def externals(ex):
    dot=lambda x,y: sum(p*q for p,q in zip(jets[x],jets[y]))
    return ex.subs({sdot(x,y):dot(x,y) for x in ext for y in ext})
result={}
for order in range(0,W+1,2):
    result[order]={}
    for name,(integrand,pref) in parts.items():
        ex=sp.expand(integrand).coeff(w,order); acc={}
        if ex!=0:
            for (n,st),coef in F2.loop2(ex,ext,Is).items():
                for nums,rest in F.to_position(externals(p2**n*st),ext,jets,g2.dvec,g2.Dn,delta=DELTAS,prec=PREC,base=dd,extra=pref*sp.pi**dd/(2*sp.pi)**(2*dd)*coef):
                    old=acc.get(rest,(0,0,0)); acc[rest]=tuple(o+x for o,x in zip(old,nums))
        result[order][name]={str(k):tuple(str(x) for x in v) for k,v in acc.items()}
        print(f'  {SECTOR} order w^{order}  {name:14s} {len(acc)} structures   %.0fs'%(time.time()-t0),flush=True)
pickle.dump({'W':W,'sector':SECTOR,'delta':str(DELTA),'result':result},open(sys.argv[3],'wb'))
print(SECTOR,'done %.0fs'%(time.time()-t0),flush=True)
