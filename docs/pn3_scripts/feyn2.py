"""Two-loop part of the momentum-space engine (docs/fokker_3pn.md section 12): cubic vertex with a test tensor (source of the
second-order field), contraction of two sources through the propagator, reduction to the integrals K of kite.py."""
import sympy as sp, itertools, functools
import feyn as F
from feyn import w, I, dd, CD, sdot, mdot, Vec, Leg, trunc
import kite as KT
class Shifted:
    """leg with m extra time derivatives"""
    def __init__(s,leg,m): s.leg=leg; s.m=m; s.k=leg.k
    def tens(s,n): return s.leg.tens(n+s.m)
    def kvec(s): return {s.k:1}
class Test:
    """test tensor E = E1 E2 (stands for the second-order field in the trilinear form); derivatives are moved to the other legs"""
    E1=Vec(sp.Symbol('E1t'),{'E1':1}); E2=Vec(sp.Symbol('E2t'),{'E2':1})
    def tens(s,n): return [(sp.Integer(1),Test.E1,Test.E2)] if n==0 else []
def _dopts(slot,legs,X):
    """options for (lower) derivative on legs[slot] contracted with upper vector X: list of (counts tuple, factor)"""
    L=legs[slot]; opts=[]; z=[0,0,0]
    if isinstance(L,Test):
        others=[i for i in range(3) if i!=slot]
        for o in others:
            if X.t!=0:
                c=list(z); c[o]=1; opts.append((tuple(c),-X.t))
        sp_=-sum(cc*sdot(legs[o].k,n) for o in others for n,cc in X.s.items())
        if sp_!=0: opts.append((tuple(z),I*sp_))
    else:
        if X.t!=0:
            c=list(z); c[slot]=1; opts.append((tuple(c),X.t))
        sp_=sum(cc*sdot(L.k,n) for n,cc in X.s.items())
        if sp_!=0: opts.append((tuple(z),I*sp_))
    return opts
def _ddopts(s1,s2,legs):
    """options for d_r(leg s1) d^r(leg s2)"""
    def tparts(s):       # time-derivative operator as list of (counts, coefficient)
        z=[0,0,0]
        if isinstance(legs[s],Test):
            out=[]
            for o in [i for i in range(3) if i!=s]:
                c=list(z); c[o]=1; out.append((tuple(c),-1))
            return out
        c=list(z); c[s]=1; return [(tuple(c),1)]
    def kparts(s):       # spatial momentum as list of (name, coefficient)
        if isinstance(legs[s],Test): return [(legs[o].k,-1) for o in range(3) if o!=s]
        return [(legs[s].k,1)]
    opts=[]
    for c1,f1 in tparts(s1):
        for c2,f2 in tparts(s2): opts.append((tuple(x+y for x,y in zip(c1,c2)),-f1*f2))
    opts.append(((0,0,0),-sum(f1*f2*sdot(n1,n2) for n1,f1 in kparts(s1) for n2,f2 in kparts(s2))))
    return opts
def cubic(A,B,C,W,cd=CD):
    """the form (8.8): A undifferentiated, B and C differentiated; any of them may be a Test tensor"""
    legs=[A,B,C]; tot=0; total=0; half=sp.Rational(1,2)
    cache={}
    def tens(i,n):
        if (i,n) not in cache:
            out=[]
            for c,X0,Y0 in legs[i].tens(n):
                out+=[(c/2,X0,Y0),(c/2,Y0,X0)]
            cache[(i,n)]=out
        return cache[(i,n)]
    def add(opts_list,builder):
        """opts_list: list of option lists (to be multiplied); builder(XA,YA,XB,YB,XC,YC) -> list of contraction factors after choosing vectors"""
        pass
    # enumerate derivative-count patterns lazily: because the vectors contracted with derivatives depend on the tensor terms,
    # loop over tensor terms for every count pattern up to 2 per leg
    for nA in range(0,3):
        for nB in range(0,3):
            for nC in range(0,3):
                if nA+nB+nC>2: continue
                TA,TB,TC=tens(0,nA),tens(1,nB),tens(2,nC)
                if not (TA and TB and TC): continue
                n=(nA,nB,nC)
                for cA,XA,YA in TA:
                    for cB,XB,YB in TB:
                        for cC,XC,YC in TC:
                            pre=cA*cB*cC
                            def pick2(o1,o2):
                                return sum(f1*f2 for c1,f1 in o1 for c2,f2 in o2 if tuple(x+y for x,y in zip(c1,c2))==n)
                            def pick1(o):
                                return sum(f for c,f in o if c==n)
                            val=0
                            f=pick2(_dopts(1,legs,XA),_dopts(2,legs,YA))
                            if f!=0: val+=f*(-half*mdot(XB,XC)*mdot(YB,YC)+cd*half*mdot(XB,YB)*mdot(XC,YC))
                            f=pick1(_ddopts(1,2,legs))
                            if f!=0: val+=f*(mdot(XA,XB)*mdot(YA,XC)*mdot(YB,YC)-cd*mdot(XA,XB)*mdot(YA,YB)*mdot(XC,YC))
                            f5=pick2(_dopts(1,legs,YC),_dopts(2,legs,YB)); f6=pick2(_dopts(1,legs,YB),_dopts(2,legs,YC))
                            if f5!=0 or f6!=0: val+=mdot(XA,XB)*mdot(YA,XC)*(-f5+f6)
                            if val!=0: tot+=pre*val
                total+=trunc(tot,W); tot=0
    return total
def source(a,b,W):
    """E^{ab}(E) = sum over the six orderings of the cubic form with legs a, b and the test tensor; returns list of (coeff, P, Q) and eta coefficient:
       E_{kl} = sum coeff P_k Q_l + ceta eta_kl   (covariant components; contraction with a second source by `contract`)"""
    T=Test(); V=0
    for perm in itertools.permutations([a,b,T]): V+=cubic(*perm,W)
    V=sp.expand(V)
    E1t,E2t=sp.Symbol('E1t'),sp.Symbol('E2t'); e12=sdot('E1','E2')
    ceta=V.coeff(e12); V=sp.expand(V-ceta*e12+ceta*E1t*E2t)      # E1.E2 (spatial) = eta(E1,E2) + E1t E2t
    names=sorted({str(s_).replace('E1.','').replace('.E1','') for s_ in V.free_symbols if 'E1' in str(s_) and str(s_)!='E1t'}|{str(s_).replace('E2.','').replace('.E2','') for s_ in V.free_symbols if 'E2' in str(s_) and str(s_)!='E2t'})
    basis1=[('t',E1t)]+[(n,sdot(n,'E1')) for n in names]; basis2=[('t',E2t)]+[(n,sdot(n,'E2')) for n in names]
    terms=[]
    for n1,s1 in basis1:
        V1=V.coeff(s1)
        if V1==0: continue
        for n2,s2 in basis2:
            c=V1.coeff(s2)
            if c==0: continue
            # the linear form E -> E.t corresponds to the covector (-1; 0), the form E -> n.E to (0; n)
            P=Vec(-1,{}) if n1=='t' else Vec(0,{n1:1}); Q=Vec(-1,{}) if n2=='t' else Vec(0,{n2:1})
            terms.append((c,P,Q))
    chk=sp.expand(V-sum(c*mdot(P,Test.E1)*mdot(Q,Test.E2) for c,P,Q in terms)); assert chk==0, chk
    return terms,ceta
def contract(S1,S2,W):
    """S1_{kl} TR(S2)^{kl} = S1:S2 - (1/2) tr S1 tr S2"""
    t1,e1=S1; t2,e2=S2
    full=sum(c1*c2*(mdot(P1,P2)*mdot(Q1,Q2)+mdot(P1,Q2)*mdot(Q1,P2))/2 for c1,P1,Q1 in t1 for c2,P2,Q2 in t2)
    tr1=sum(c*mdot(P,Q) for c,P,Q in t1); tr2=sum(c*mdot(P,Q) for c,P,Q in t2)
    full+=e1*tr2+e2*tr1+e1*e2*(dd+1)
    return trunc(full-(tr1+e1*(dd+1))*(tr2+e2*(dd+1))/2,W)
# ------------------------------------------------------------------ two-loop integration
D=sp.symbols('D1:6'); p2=sp.Symbol('p2')
def scalar_products():
    """k.k, q.q, k.p, q.p, k.q in terms of D1..D5 and p2"""
    return {sdot('k','k'):D[0],sdot('q','q'):D[1],sdot('k','p'):(D[0]+p2-D[2])/2,sdot('p','q'):(D[1]+p2-D[3])/2,sdot('k','q'):(D[0]+D[1]-D[4])/2}
def loop2(expr,ext,Isyms):
    """int_k int_q /pi^d of expr: polynomial in the scalar products of k, q with themselves, with p and with the external vectors (degree <= 2 in the latter),
       and in the inverse propagators Isyms = (I1..I5).  Returns {(n, structure): coefficient(d)}: sum coefficient * (p2)^(d+n) * structure,
       structure = product of p.x and x.y."""
    sp_=scalar_products(); kx=[sdot('k',x) for x in ext]; qx=[sdot('q',x) for x in ext]
    exts=[sdot('p',x) for x in ext]+[sdot(x,y) for i,x in enumerate(ext) for y in ext[i:]]          # external scalars: they belong to the structure
    P=sp.Poly(sp.expand(expr),*kx,*qx); out={}
    for mon,c in P.terms():
        vs=[('k',x) for x,m in zip(ext,mon[:len(ext)]) for _ in range(m)]+[('q',x) for x,m in zip(ext,mon[len(ext):]) for _ in range(m)]
        if len(vs)==0: num=[(c,1)]
        elif len(vs)==1:
            l,x=vs[0]; num=[(c*sdot(l,'p')/p2,sdot('p',x))]
        elif len(vs)==2:
            (l1,x1),(l2,x2)=vs; ll=sdot(l1,l2); lp=sdot(l1,'p')*sdot(l2,'p')/p2
            num=[(c*(ll-lp)/(dd-1),sdot(x1,x2)),(c*(dd*lp-ll)/(dd-1)/p2,sdot('p',x1)*sdot('p',x2))]
        else: raise NotImplementedError('tensor rank > 2')
        for cc,struct in num:
            e_=sp.expand(sp.expand(cc*p2**4).subs(sp_))
            Q=sp.Poly(e_,*D,*Isyms,p2,*exts)
            for m2,c2 in Q.terms():
                assert c2.free_symbols<={dd,CD}, ('unexpected symbols in a coefficient',c2.free_symbols)
                idx=[m2[5+i]-m2[i] for i in range(5)]
                key=(m2[10]-4-sum(idx),struct*sp.Mul(*[g**e for g,e in zip(exts,m2[11:])]))
                out[key]=out.get(key,0)+c2*sp.sympify(KT.kite(*idx)).subs(KT.d,dd)
    return out
# ------------------------------------------------------------------ quartic vertex and world-line couplings
def quartic(A1,A2,B,C,W,cd=CD):
    """fourth-order part of the action density with undifferentiated factors A1, A2 and differentiated factors B, C (Leg objects):
       L4 = -1/2 h_am h_bn d_r h^ab d^r h^mn - (hh)_am d_r h^ab d^r h^m_b + (c/2)(h_ab d_r h^ab)(h_mn d^r h^mn) + c (hh)_ab d_r h^ab d^r h
            + h^rs h_am d_r h^ab d_s h^m_b - c h^rs h_ab d_r h^ab d_s h + (hh)_ab (d_m h^an d_n h^bm - d_m h^am d_n h^bn)"""
    tot=0; total=0; half=sp.Rational(1,2)
    def sym(L,n): 
        out=[]
        for c,X,Y in L.tens(n): out+=[(c/2,X,Y),(c/2,Y,X)]
        return out
    for nB in (0,1):
        for nC in (0,1):
            for c1,X1,Y1 in sym(A1,0):
                for c2,X2,Y2 in sym(A2,0):
                    for cB,XB,YB in sym(B,nB):
                        for cC,XC,YC in sym(C,nC):
                            pre=c1*c2*cB*cC
                            def dX(L,n,X):      # (lower) derivative on leg L contracted with upper vector X, with n time derivatives chosen
                                return X.t if n==1 else I*sum(cc*sdot(L.k,nm) for nm,cc in X.s.items())
                            dd_=(-1 if (nB,nC)==(1,1) else (-sdot(B.k,C.k) if (nB,nC)==(0,0) else 0))
                            val=0
                            if dd_!=0:
                                val+=dd_*(-half*mdot(X1,XB)*mdot(Y1,XC)*mdot(X2,YB)*mdot(Y2,YC)
                                          -mdot(Y1,X2)*mdot(X1,XB)*mdot(Y2,XC)*mdot(YB,YC)
                                          +cd*half*mdot(X1,XB)*mdot(Y1,YB)*mdot(X2,XC)*mdot(Y2,YC)
                                          +cd*mdot(Y1,X2)*mdot(X1,XB)*mdot(Y2,YB)*mdot(XC,YC))
                            f=dX(B,nB,X1)*dX(C,nC,Y1)
                            if f!=0: val+=f*(mdot(X2,XB)*mdot(Y2,XC)*mdot(YB,YC)-cd*mdot(X2,XB)*mdot(Y2,YB)*mdot(XC,YC))
                            f7=dX(B,nB,YC)*dX(C,nC,YB)-dX(B,nB,YB)*dX(C,nC,YC)
                            if f7!=0: val+=f7*mdot(Y1,X2)*mdot(X1,XB)*mdot(Y2,XC)
                            if val!=0: tot+=pre*val
            total+=trunc(tot,W); tot=0
    return total
def wl_bilinear(t1,t2,P,W,cd=CD):
    """B(h,h') with L_P^(2)[h] = B(h,h) (per unit mass):  -[gam q2(h,h')/2 - gam^3 Q1(h) Q1(h')/8];  t1, t2: tensor terms (c, X, Y)"""
    v='v'+P; U=Vec(1,{v:w}); u=mdot(U,U); x_=sp.Symbol('x')
    gam=lambda pw: trunc(sp.series((1-x_)**sp.Rational(-pw,2),x_,0,W//2+2).removeO().subs(x_,w**2*sdot(v,v)),W)
    tot=0
    for c1,X0,Y0 in t1:
        for c2,Xp0,Yp0 in t2:
            acc=0
            for X,Y in ((X0,Y0),(Y0,X0)):
                for Xp,Yp in ((Xp0,Yp0),(Yp0,Xp0)):
                    hUU=mdot(X,U)*mdot(Y,U); hpUU=mdot(Xp,U)*mdot(Yp,U); t1_=mdot(X,Y); t1p=mdot(Xp,Yp)
                    hhp=mdot(U,X)*mdot(Y,Xp)*mdot(Yp,U); trhh=mdot(X,Xp)*mdot(Y,Yp)
                    Q2=-(2*hhp-cd*(t1_*hpUU+t1p*hUU)+u*(-cd*trhh+cd**2*t1_*t1p))/2
                    Q1=hUU-cd*u*t1_; Q1p=hpUU-cd*u*t1p
                    acc+=(-(gam(1)*Q2/2-gam(3)*Q1*Q1p/8))/4
            tot+=c1*c2*acc
    return trunc(tot,W)
def tensor_of(V):
    """bilinear form V(E1,E2) -> (terms, ceta) as in source()"""
    V=sp.expand(V); E1t,E2t=sp.Symbol('E1t'),sp.Symbol('E2t'); e12=sdot('E1','E2')
    ceta=V.coeff(e12); V=sp.expand(V-ceta*e12+ceta*E1t*E2t)      # E1.E2 (spatial) = eta(E1,E2) + E1t E2t
    names=sorted({str(s_).replace('E1.','').replace('.E1','') for s_ in V.free_symbols if 'E1' in str(s_) and str(s_)!='E1t'}|{str(s_).replace('E2.','').replace('.E2','') for s_ in V.free_symbols if 'E2' in str(s_) and str(s_)!='E2t'})
    basis1=[('t',E1t)]+[(n,sdot(n,'E1')) for n in names]; basis2=[('t',E2t)]+[(n,sdot(n,'E2')) for n in names]; terms=[]
    for n1,s1 in basis1:
        V1=V.coeff(s1)
        if V1==0: continue
        for n2,s2 in basis2:
            c=V1.coeff(s2)
            if c==0: continue
            terms.append((c,Vec(-1,{}) if n1=='t' else Vec(0,{n1:1}),Vec(-1,{}) if n2=='t' else Vec(0,{n2:1})))
    assert sp.expand(V-sum(c*mdot(P,Test.E1)*mdot(Q,Test.E2) for c,P,Q in terms))==0
    return terms,ceta
def wl_source(leg,P,W):
    """M^(P)(E) = 2 B_P(h, E): tensor of the world-line source of particle P induced by the potential `leg` evaluated on the world-line"""
    return tensor_of(2*wl_bilinear(leg.tens(0),[(sp.Integer(1),Test.E1,Test.E2)],P,W))
ROUTE={'k1':[(1,'k')],'k2':[(1,'p'),(-1,'k')],'q1':[(-1,'q')],'q2':[(1,'q'),(-1,'p')]}
def route(ex,Isyms):
    """momenta k1 = k, k2 = p - k, q1 = -q, q2 = q - p; inverse propagators I_k1.. -> I1..I4"""
    sub={}
    for s_ in ex.free_symbols:
        n=str(s_)
        if '.' in n:
            x,y=n.split('.'); val=0
            for c1,u in ROUTE.get(x,[(1,x)]):
                for c2,v in ROUTE.get(y,[(1,y)]): val+=c1*c2*(p2 if (u,v)==('p','p') else sdot(u,v))
            sub[s_]=val
    sub.update({sp.Symbol('I_k1'):Isyms[0],sp.Symbol('I_q1'):Isyms[1],sp.Symbol('I_k2'):Isyms[2],sp.Symbol('I_q2'):Isyms[3]})
    return sp.expand(ex.subs(sub,simultaneous=True))
