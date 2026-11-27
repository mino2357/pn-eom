"""Unit tests of the building blocks against independent brute-force evaluations (no code shared with the tested routines
beyond the routine under test).  Each test prints PASS/FAIL; the script exits with status 1 if any test fails.

 A  index forms of the cubic and quartic parts of the action density (eqs. (8.8), (12.3)) vs the exact density evaluated numerically
 B  abstract contraction routines feyn.F3, feyn2.cubic (with and without a test tensor), feyn2.quartic vs numpy contraction of (8.8), (12.3)
 C  feyn2.tensor_of / contract vs numpy
 D  time derivatives of the potentials (feyn.Leg) vs symbolic differentiation of S(t) exp(-i k.y(t)); PN-weight homogeneity
 E  combinatorics of the tensor one-loop formula (feyn.pairings) vs explicit symmetrization
 F  Fourier transform to position space (feyn.to_position) vs direct differentiation
 G  two-loop reduction (kite.py): the two triangle rules, symmetries, numerator formula
Usage: python3 verify_units.py"""
import sys, itertools, random, numpy as np, sympy as sp
import feyn as F, feyn2 as F2, kite as KT, g2
from feyn import Vec, sdot, mdot, w, I, CD, dd
rng=np.random.default_rng(12345); FAIL=[]
def report(name,err,tol=1e-9):
    ok=bool(err<tol); print(f'{"PASS" if ok else "FAIL"}  {name}   (error {err:.1e})',flush=True)
    if not ok: FAIL.append(name)
# ---------------------------------------------------------------------------------------------- A
def exact_density(h,dh,cdv,eta):
    """gauge-fixed density for gothic^{ab} = eta + h, dh[r,a,b] = d_r h^{ab}; returns the value"""
    Gu=eta+h; N=np.linalg.inv(Gu)
    Cc=np.einsum('am,bn->abmn',N,N)-cdv*np.einsum('ab,mn->abmn',N,N)
    t1=-0.5*np.einsum('abmn,rs,rab,smn->',Cc,Gu,dh,dh)
    t2=np.einsum('ab,man,nbm->',N,dh,dh)-np.einsum('ab,mam,nbn->',N,dh,dh)
    return t1+t2
def index_forms(h,dh,cdv,eta):
    """L3 and L4 from (8.8) and (12.3)"""
    lo=lambda T: eta@T@eta
    hl=lo(h); dhl=np.einsum('ac,rcd,db->rab',eta,dh,eta); dhm=np.einsum('rab,bc->rac',dh,eta)       # d_r h_{ab}, d_r h^a_b
    tr=np.einsum('ab,rab->r',eta,dh); up=lambda v: eta@v                                           # d_r h, raise derivative index
    dhu=np.einsum('rs,sab->rab',eta,dh)                                                            # d^r h^{ab}
    L3=(-0.5*np.einsum('rs,rmn,smn->',h,dhl,dh)+0.5*cdv*np.einsum('rs,r,s->',h,tr,tr)
        +np.einsum('am,rab,rmb->',hl,dh,np.einsum('rs,smb->rmb',eta,dhm))-cdv*np.einsum('ab,rab,r->',hl,dh,up(tr))
        -np.einsum('ab,man,nbm->',hl,dh,dh)+np.einsum('ab,mam,nbn->',hl,dh,dh))
    hh=hl@eta@hl                                                                                    # (hh)_{ab}
    hdh=np.einsum('ab,rab->r',hl,dh)
    L4=(-0.5*np.einsum('am,bn,rab,rmn->',hl,hl,dh,dhu)-np.einsum('am,rab,rmb->',hh,dh,np.einsum('rs,smb->rmb',eta,dhm))
        +0.5*cdv*np.einsum('r,r->',hdh,up(hdh))+cdv*np.einsum('ab,rab,r->',hh,dh,up(tr))
        +np.einsum('rs,am,rab,smb->',h,hl,dh,dhm)-cdv*np.einsum('rs,ab,rab,s->',h,hl,dh,tr)
        +np.einsum('ab,man,nbm->',hh,dh,dh)-np.einsum('ab,mam,nbn->',hh,dh,dh))
    return L3,L4
for D_ in (4,6):
    eta=np.diag([-1.0]+[1.0]*(D_-1)); cdv=1.0/(D_-2)
    h=rng.normal(size=(D_,D_)); h=(h+h.T)/2; dh=rng.normal(size=(D_,D_,D_)); dh=(dh+dh.transpose(0,2,1))/2
    NF=64; rho=0.02; lams=rho*np.exp(2j*np.pi*np.arange(NF)/NF)                                    # Cauchy integral on |lambda| = rho: exact up to aliasing rho^64
    vals_=np.array([exact_density(l*h,l*dh,cdv,eta) for l in lams]); c=[np.mean(vals_*lams**(-n)) for n in range(6)]
    L3,L4=index_forms(h,dh,cdv,eta)
    report(f'A  cubic index form (8.8), {D_} space-time dimensions',abs(c[3]-L3)/abs(L3),1e-9)
    report(f'A  quartic index form (12.3), {D_} space-time dimensions',abs(c[4]-L4)/abs(L4),1e-9)
# ---------------------------------------------------------------------------------------------- B
class FakeLeg:
    """leg with tensor c (X Y + Y X)/2, spatial momentum name k, and time dependence exp(lam t): n-th time derivative = lam^n * tensor"""
    def __init__(s,k,lamv,terms): s.k=k; s.lam=lamv; s.terms=terms
    def tens(s,n): return [(c*s.lam**n,X,Y) for c,X,Y in s.terms]
NS=4; names=[]; vals={}
def rvec(name):
    names.append(name); vals[name]=rng.normal(size=NS); return Vec(sp.Float(rng.normal()),{name:1})
def numvec(X): return np.concatenate([[float(X.t)],sum(float(c)*vals[n] for n,c in X.s.items())]) if X.s else np.concatenate([[float(X.t)],np.zeros(NS)])
def numeric(ex,cdv):
    sub={CD:cdv}
    for s_ in ex.free_symbols:
        n=str(s_)
        if '.' in n:
            x,y=n.split('.'); sub[s_]=float(vals[x]@vals[y])
    return complex(sp.N(ex.subs(sub)))
def make_legs(nleg,conserve=True):
    legs=[]; ks=[]; lam=[]
    for j in range(nleg):
        kn='K%d'%j; vals[kn]=rng.normal(size=NS); ks.append(kn); lam.append(rng.normal())
    if conserve:
        vals[ks[-1]]=-sum(vals[k] for k in ks[:-1]); lam[-1]=-sum(lam[:-1])
    for j in range(nleg):
        terms=[(sp.Float(rng.normal()),rvec('x%d_%d'%(j,i)),rvec('y%d_%d'%(j,i))) for i in range(2)]
        legs.append(FakeLeg(ks[j],sp.Float(lam[j]),terms))
    return legs
def tensors(leg):
    eta=np.diag([-1.0]+[1.0]*NS); h=np.zeros((NS+1,NS+1),dtype=complex)
    for c,X,Y in leg.terms:
        x,y=numvec(X),numvec(Y); h+=float(c)*(np.outer(x,y)+np.outer(y,x))/2
    kap=np.concatenate([[float(leg.lam)],1j*vals[leg.k]])       # lower-index derivative: (d_t, d_i) -> (lam, i k)
    return h,np.einsum('r,ab->rab',kap,h)
def F_direct(A,B,C,cdv):
    eta=np.diag([-1.0]+[1.0]*NS); hA,_=tensors(A); hB,dB=tensors(B); hC,dC=tensors(C); lo=lambda T: eta@T@eta
    dBl=np.einsum('ac,rcd,db->rab',eta,dB,eta); trB=np.einsum('ab,rab->r',eta,dB); trC=np.einsum('ab,rab->r',eta,dC)
    dCm=np.einsum('rab,bc->rac',dC,eta); dCu=np.einsum('rs,sab->rab',eta,dC)
    return (-0.5*np.einsum('rs,rmn,smn->',hA,dBl,dC)+0.5*cdv*np.einsum('rs,r,s->',hA,trB,trC)
            +np.einsum('am,rab,rmb->',lo(hA),dB,np.einsum('rs,smb->rmb',eta,dCm))-cdv*np.einsum('ab,rab,r->',lo(hA),dB,eta@trC)
            -np.einsum('ab,man,nbm->',lo(hA),dB,dC)+np.einsum('ab,mam,nbn->',lo(hA),dB,dC))
def F4_direct(A1,A2,B,C,cdv):
    eta=np.diag([-1.0]+[1.0]*NS); h1,_=tensors(A1); h2,_=tensors(A2); hB,dB=tensors(B); hC,dC=tensors(C); lo=lambda T: eta@T@eta
    h1l,h2l=lo(h1),lo(h2); hh=h1l@eta@h2l; trC=np.einsum('ab,rab->r',eta,dC); dCm=np.einsum('rab,bc->rac',dC,eta); dCu=np.einsum('rs,sab->rab',eta,dC)
    return (-0.5*np.einsum('am,bn,rab,rmn->',h1l,h2l,dB,dCu)-np.einsum('am,rab,rmb->',hh,dB,np.einsum('rs,smb->rmb',eta,dCm))
            +0.5*cdv*np.einsum('ab,rab,mn,rmn->',h1l,dB,h2l,dCu)+cdv*np.einsum('ab,rab,r->',hh,dB,eta@trC)
            +np.einsum('rs,am,rab,smb->',h1,h2l,dB,dCm)-cdv*np.einsum('rs,ab,rab,s->',h1,h2l,dB,trC)
            +np.einsum('ab,man,nbm->',hh,dB,dC)-np.einsum('ab,mam,nbn->',hh,dB,dC))
cdv=0.37; WBIG=50
A_,B_,C_=make_legs(3)
ref=F_direct(A_,B_,C_,cdv)
report('B  feyn.F3 vs numpy contraction of (8.8)',abs(numeric(F.F3(A_,B_,C_,WBIG,CD),cdv)-ref)/abs(ref))
report('B  feyn2.cubic vs numpy contraction of (8.8)',abs(numeric(F2.cubic(A_,B_,C_,WBIG),cdv)-ref)/abs(ref))
# test tensor: sum over the six orderings with the third leg replaced by the test tensor, then contracted with that leg
refsum=sum(F_direct(*p_,cdv) for p_ in itertools.permutations([A_,B_,C_]))
src=F2.source(A_,B_,WBIG); hC,_=tensors(C_); eta=np.diag([-1.0]+[1.0]*NS)
S=np.zeros((NS+1,NS+1),dtype=complex)
for c,P,Q in src[0]:
    cn=numeric(sp.sympify(c),cdv); pv,qv=numvec(P),numvec(Q); S+=cn*np.outer(eta@pv,eta@qv)        # covariant components
S+=numeric(sp.sympify(src[1]),cdv)*eta
report('B  feyn2.source (derivatives moved off the test tensor) vs numpy',abs(np.einsum('ab,ab->',S,hC)-refsum)/abs(refsum))
L4=make_legs(4,conserve=False); ref4=F4_direct(*L4,cdv)
report('B  feyn2.quartic vs numpy contraction of (12.3)',abs(numeric(F2.quartic(*L4,WBIG),cdv)-ref4)/abs(ref4))
# ---------------------------------------------------------------------------------------------- C
def rand_source():
    terms=[(sp.Float(rng.normal()),rvec('p%d'%random.randrange(10**9)),rvec('q%d'%random.randrange(10**9))) for _ in range(3)]; ce=sp.Float(rng.normal())
    V=sum(c*mdot(P,F2.Test.E1)*mdot(Q,F2.Test.E2) for c,P,Q in terms)+ce*mdot(F2.Test.E1,F2.Test.E2)
    S=sum(float(c)*np.outer(eta@numvec(P),eta@numvec(Q)) for c,P,Q in terms)+float(ce)*eta
    return F2.tensor_of(V),(S+S.T)/2
(T1,S1),(T2,S2)=rand_source(),rand_source()
tr=lambda S: np.einsum('ab,ab->',eta,S)
ref=np.einsum('ab,ac,bd,cd->',S1,eta,eta,S2)-0.5*tr(S1)*tr(S2)
val=complex(sp.N(F2.contract(T1,T2,WBIG).subs({dd:NS}).subs({s_:float(vals[str(s_).split('.')[0]]@vals[str(s_).split('.')[1]]) for s_ in F2.contract(T1,T2,WBIG).free_symbols if '.' in str(s_)})))
report('C  feyn2.tensor_of / contract (S : TR S\') vs numpy',abs(val-ref)/abs(ref))
# ---------------------------------------------------------------------------------------------- D
Wt=4; leg=F.Leg('a','k',Wt); t=sp.Symbol('t'); lamb=sp.Symbol('lam')
v0=sp.Matrix([sp.Rational(3,7),-sp.Rational(2,5),sp.Rational(1,3)]); a0=sp.Matrix([sp.Rational(1,2),sp.Rational(1,5),-sp.Rational(3,4)]); kv=sp.Matrix([sp.Rational(2,3),sp.Rational(5,7),-sp.Rational(1,2)])
y=lamb*v0*t+lamb**2*a0*t**2/2; v=y.diff(t); gam=1/sp.sqrt(1-v.dot(v)); U=[sp.Integer(1)]+list(v)
ph=sp.exp(-I*kv.dot(y)); err=0
subs_={sdot('k','va'):kv.dot(v0),sdot('aa','k'):kv.dot(a0),sdot('va','va'):v0.dot(v0),sdot('aa','va'):v0.dot(a0),sdot('aa','aa'):a0.dot(a0),sdot('k','k'):kv.dot(kv)}
for n in range(0,3):
    for (mu,nu) in ((0,0),(0,1),(1,2)):
        exact=sp.diff(gam*U[mu]*U[nu]*ph,t,n).subs(t,0)
        exact=sp.series(exact,lamb,0,Wt+1).removeO()
        mine=0
        for c,X,Y in leg.G[n]:
            comp=lambda Z,i: (Z.t if i==0 else sum(cc*{'va':v0,'aa':a0}[nm][i-1] for nm,cc in Z.s.items()))
            mine+=c*(comp(X,mu)*comp(Y,nu)+comp(Y,mu)*comp(X,nu))/2
        mine=F.trunc(sp.expand(mine.subs(subs_)),Wt)
        diff=sp.expand(mine.subs(w,lamb)-exact)
        err=max(err,max([abs(complex(diff.coeff(lamb,j))) for j in range(Wt+1)]))
report('D  time derivatives of S exp(-ik.y) (feyn.Leg.G) vs symbolic differentiation, through weight 4',err)
def weight_defect(ex):
    """0 iff every power w^n multiplies terms of degree n under v -> L v, a -> L^2 a"""
    Lm=sp.Symbol('Lm'); wt={'va':1,'vb':1,'aa':2,'ab':2}; sub={}
    for s_ in ex.free_symbols:
        n=str(s_)
        if '.' in n:
            x,y=n.split('.'); sub[s_]=Lm**(wt.get(x,0)+wt.get(y,0))*s_
    return sp.expand(ex.subs(sub,simultaneous=True)-ex.subs(w,w*Lm))
la,la2,lb=F.Leg('a','k',2),F.Leg('a','kp',2),F.Leg('b','q',2)
defect=weight_defect(F.F3(la,la2,lb,2,CD))
report('D  PN-weight homogeneity of the cubic integrand (w^n <-> n velocities)',0.0 if defect==0 else 1.0)
# ---------------------------------------------------------------------------------------------- E
def sym_contract(nvec,r,pvec,ws):
    """{[delta]^r [p]^(n-2r)} contracted with vectors ws, by explicit summation over distinct tensor terms"""
    n=len(ws); tot=0; seen=set()
    for perm in itertools.permutations(range(n)):
        pairs=tuple(sorted(tuple(sorted(perm[2*i:2*i+2])) for i in range(r))); rest=tuple(sorted(perm[2*r:]))
        if (pairs,rest) in seen: continue
        seen.add((pairs,rest))
        tot+=np.prod([ws[i]@ws[j] for i,j in pairs])*np.prod([pvec@ws[i] for i in rest])
    return tot
vals['p']=rng.normal(size=NS); err=0
for n in (2,3,4):
    nm=['e%d'%i for i in range(n)]
    for x in nm: vals[x]=rng.normal(size=NS)
    for r in range(n//2+1):
        ex=F.pairings(nm,r); sub={s_:(float(vals['p']@vals['p']) if str(s_)=='p2' else float(vals[str(s_).split('.')[0]]@vals[str(s_).split('.')[1]])) for s_ in ex.free_symbols}
        ref=sym_contract(n,r,vals['p'],[vals[x] for x in nm]); err=max(err,abs(float(ex.subs(sub))-ref)/abs(ref))
report('E  pairings (tensor one-loop combinatorics) vs explicit symmetrization, rank <= 4',err)
# ---------------------------------------------------------------------------------------------- F
jets={'va':g2.A[1],'vb':g2.B[1],'aa':g2.A[2],'ab':g2.B[2]}; ext=['va','vb','aa','ab']; p2=sp.Symbol('p2')
terms=F.to_position(sdot('p','va')*sdot('p','vb')*p2**(-2),ext,jets,g2.dvec,g2.Dn,base=0)      # (p.va)(p.vb)/p^4 in three dimensions
got=F.rationalize(tuple((num*8*sp.pi,rest) for num,rest in terms)) if False else None
Dexp=sp.sqrt(sum(x*x for x in g2.dvec)); ddv=lambda e_,x: sum(jets[x][i]*sp.diff(e_,g2.dvec[i]) for i in range(3))
ref=ddv(ddv(Dexp,'va'),'vb')/(8*sp.pi)                                                          # 1/p^4 <-> -r/(8 pi), p -> i d/dd
pt={s_:sp.Rational(random.randint(1,9),random.randint(2,7)) for s_ in list(g2.dvec)+list(g2.A[1])+list(g2.B[1])}
val=sum(sp.N(num,30)*rest.subs(g2.Dn,Dexp).subs(pt) for num,rest in terms)
report('F  Fourier transform to position space vs direct differentiation',abs(complex(sp.N(val-ref.subs(pt))))/abs(complex(sp.N(ref.subs(pt)))),1e-20)
# ---------------------------------------------------------------------------------------------- G
dv=sp.Rational(37,10); Nn=lambda e_: sp.N(e_.subs(KT.d,dv),25); err=0
def kq(a1,a2,a3,a4,a5): return (a2*(KT.kite(a1,a2+1,a3,a4,a5-1)-KT.kite(a1-1,a2+1,a3,a4,a5))+a4*(KT.kite(a1,a2,a3,a4+1,a5-1)-KT.kite(a1,a2,a3-1,a4+1,a5)))/(KT.d-a2-a4-2*a5)
for a in ((1,1,1,1,1),(2,1,1,1,1),(1,2,1,1,2),(2,1,1,2,1),(1,1,2,2,1),(3,1,1,1,1)):
    v0_=Nn(KT.kite(*a)); err=max(err,abs(Nn(kq(*a))-v0_)/abs(v0_),abs(Nn(KT.kite(a[1],a[0],a[3],a[2],a[4]))-v0_)/abs(v0_),abs(Nn(KT.kite(a[2],a[3],a[0],a[1],a[4]))-v0_)/abs(v0_))
for a in ((1,1,1,1),(2,1,1,1),(1,2,2,1)):
    a1,a2,a3,a4=a; lhs=(KT.d-a1-a3)*KT.kite(a1,a2,a3,a4,0)
    rhs=a1*(KT.kite(a1+1,a2,a3,a4,-1)-KT.kite(a1+1,a2-1,a3,a4,0))+a3*(KT.kite(a1,a2,a3+1,a4,-1)-KT.kite(a1,a2,a3+1,a4-1,0))
    err=max(err,abs(Nn(lhs-rhs))/abs(Nn(lhs)))
report('G  two-loop reduction: both triangle rules, symmetries, numerator on the central line',float(err),1e-18)
# identities that are not used by the reduction, with numerators on any line (indices of both signs):
#   d/dk.k     : (d-2a1-a3-a5) K = a3 3+(1- - p2) K + a5 5+(1- - 2-) K;      d/dk.(k-p) : (d-a1-2a3-a5) K = a1 1+(3- - p2) K + a5 5+(3- - 4-) K
K=KT.kite; err=0; nid=0
for a in itertools.product((-2,-1,1,2),(-1,1,2),(-1,1,2),(-2,-1,1,2),(-1,1,2)):
    a1,a2,a3,a4,a5=a
    l1=(KT.d-2*a1-a3-a5)*K(*a); r1=a3*(K(a1-1,a2,a3+1,a4,a5)-K(a1,a2,a3+1,a4,a5))+a5*(K(a1-1,a2,a3,a4,a5+1)-K(a1,a2-1,a3,a4,a5+1))
    l2=(KT.d-a1-2*a3-a5)*K(*a); r2=a1*(K(a1+1,a2,a3-1,a4,a5)-K(a1+1,a2,a3,a4,a5))+a5*(K(a1,a2,a3-1,a4,a5+1)-K(a1,a2,a3,a4-1,a5+1))
    for l,r in ((l1,r1),(l2,r2)):
        sc=max(abs(Nn(sp.sympify(l))),abs(Nn(sp.sympify(r))),sp.Float(10)**-30); err=max(err,abs(Nn(sp.sympify(l-r)))/sc); nid+=1
report(f'G  two-loop reduction: {nid} independent integration-by-parts identities, numerators on any line',float(err),1e-18)
# ---------------------------------------------------------------------------------------------- H
# two-loop integration routine loop2 on integrands without the line k-q: product of two one-loop integrals, evaluated independently with the
# one-loop tensor formula  int_k k^i/(k^2 (k-p)^2) = Gt(1,1;1,0) p^i,   int_k k^i k^j/(..) = Gt(1,1;2,1) p2 delta^ij + Gt(1,1;2,0) p^i p^j   (times (p2)^(d/2-2))
Isy=sp.symbols('I1:6'); p2s=F2.p2; ex_=['va','vb']; kx=lambda x: sdot('k',x); qx=lambda x: sdot('q',x); px=lambda x: sdot('p',x)
prop=Isy[0]*Isy[1]*Isy[2]*Isy[3]; G11=F.Gt(1,1,0,0)
cases=[(kx('va')*qx('vb')*prop, F.Gt(1,1,1,0)**2*px('va')*px('vb')*p2s**(-4)),
       (kx('va')*kx('vb')*prop, G11*(F.Gt(1,1,2,1)*p2s*sdot('va','vb')+F.Gt(1,1,2,0)*px('va')*px('vb'))*p2s**(-4)),
       (px('va')*sdot('va','vb')*qx('vb')*prop*(1+CD), (1+CD)*px('va')*sdot('va','vb')*G11*F.Gt(1,1,1,0)*px('vb')*p2s**(-4)),
       (sdot('k','k')*qx('va')*qx('va')*Isy[0]*prop, G11*(F.Gt(1,1,2,1)*p2s*sdot('va','va')+F.Gt(1,1,2,0)*px('va')**2)*p2s**(-4))]
err=0; pt={dd:sp.Rational(37,10),CD:sp.Rational(3,7),p2s:sp.Rational(5,3),px('va'):sp.Rational(2,7),px('vb'):-sp.Rational(4,3),sdot('va','vb'):sp.Rational(1,5),sdot('va','va'):sp.Rational(7,2)}
for integrand,ref in cases:
    res=F2.loop2(integrand,ex_,Isy); val=sum(c*p2s**n*st for (n,st),c in res.items())
    err=max(err,abs(sp.N((val-ref).subs(pt),30))/abs(sp.N(ref.subs(pt),30)))
report('H  loop2 (tensor reduction, bookkeeping of external factors) vs products of one-loop integrals',float(err),1e-20)
print('\nALL UNIT TESTS PASSED' if not FAIL else '\nFAILED: '+', '.join(FAIL)); sys.exit(1 if FAIL else 0)
