"""O(G^2) part of the harmonic-gauge Fokker Lagrangian (two-body type terms, m_a^2 m_b), order by order in 1/c.

S_F|_{G^2} = S_3[h1] + S_m^(2)[h1,h1]:   cubic vertex of the gauge-fixed gothic action evaluated on the linear field h1,
plus the part of the point-particle action quadratic in h1.   h1 = sum_b h_b,
  h_b^{mu nu} = -4 G m_b sum_k eps^(2k)/(2k)! d_t^(2k) [ gamma_b v_b^mu v_b^nu r_b^(2k-1) ] / c^4      (time-symmetric potential)
Integrals with two legs on particle a and one on b:   int d^3x  rho_a^M r_a^(g+eta) r_b^s   (Riesz formula + recursion),
eta -> 0 at the end (uniform factor r_a^eta = analytic continuation; equals the Hadamard finite part when no pole survives).
Usage: python3 g2.py NMAX out.pkl      (NMAX = 6, 8, 10 for 1PN, 2PN, 3PN)
"""
import sympy as sp, itertools, functools, pickle, sys, time
from collections import defaultdict
R_=sp.Rational
e=sp.Symbol('epsilon'); lam=sp.Symbol('lambda'); eta=sp.Symbol('eta')
crd='txyz'; I3=range(3)
NJ=7
A=[[sp.Symbol('a%d_%d'%(n,i)) for i in I3] for n in range(NJ+1)]     # jets of particle a: A[n][i] = d^n y_a^i/dt^n
B=[[sp.Symbol('b%d_%d'%(n,i)) for i in I3] for n in range(NJ+1)]
dvec=sp.symbols('d0:3')                                                 # d = y_a - y_b
Dn=sp.Symbol('D',positive=True)
# ------------------------------------------------------------------ cubic vertex
def hs(m,n,der=None):
    m,n=min(m,n),max(m,n); return sp.Symbol('h%d%d'%(m,n)+('' if der is None else '_'+crd[der]))
wt=lambda m,n: 2 if (m,n)==(0,0) else (3 if min(m,n)==0 else 4)
def trunc(ex,nl,ne):
    ex=sp.expand(ex); out=sp.Integer(0)
    for kl in range(nl+1):
        c=ex.coeff(lam,kl)
        if c==0: continue
        out+=lam**kl*sum(c.coeff(e,k)*e**k for k in range(ne+1))
    return out
def vertex3(NMAX):
    H=sp.Matrix(4,4,lambda m,n: lam*e**wt(m,n)*hs(m,n))
    dH=[[[lam*e**(wt(a,b)+(1 if m==0 else 0))*hs(a,b,m) for m in range(4)] for b in range(4)] for a in range(4)]
    et=sp.diag(-1,1,1,1); Gu=et+H; Gd=(et-et*H*et)        # inverse gothic metric to first order in h
    L=0
    for a in range(4):
     for b in range(4):
      for m in range(4):
       for n in range(4):
        c=trunc(Gd[a,m]*Gd[b,n]-R_(1,2)*Gd[a,b]*Gd[m,n],1,NMAX)
        if c==0: continue
        for r in range(4):
         for s in range(4):
          cg=trunc(c*Gu[r,s],1,NMAX).coeff(lam,1)
          if cg==0: continue
          L+=-R_(1,2)*cg*dH[a][b][r]*dH[m][n][s]/lam**2
    for a in range(4):
     for b in range(4):
      g1=Gd[a,b].coeff(lam,1)
      if g1==0: continue
      s=0
      for m in range(4):
       for n in range(4):
        s+=dH[a][n][m]*dH[b][m][n]-dH[a][m][m]*dH[b][n][n]
      L+=g1*s/lam**2
    L=sp.expand(L)
    L=sum(L.coeff(e,k)*e**k for k in range(NMAX+1))
    # parse monomials:  coeff * eps^k * h^X * dh^Y * dh^Z
    und=[hs(m,n) for m in range(4) for n in range(m,4)]
    der=[hs(m,n,r) for m in range(4) for n in range(m,4) for r in range(4)]
    P=sp.Poly(L,e,*und,*der); out=[]
    for mon,c in P.terms():
        k=mon[0]; u=[und[i] for i,p in enumerate(mon[1:1+len(und)]) if p]; dd=[]
        for i,p in enumerate(mon[1+len(und):]): dd+=[der[i]]*p
        assert len(u)==1 and len(dd)==2
        out.append((c,k,u[0],dd[0],dd[1]))
    return out
def parse(sym):
    n=str(sym); m,nn=int(n[1]),int(n[2]); d=crd.index(n[4]) if '_' in n else None
    return m,nn,d
# ------------------------------------------------------------------ legs
def Dt(ex,J):
    return sum(sp.diff(ex,J[n][i])*J[n+1][i] for n in range(NJ) for i in I3 if ex.has(J[n][i]))
def gam(J,nmax):
    v2=sum(c*c for c in J[1]); x=sp.Symbol('x')
    return sp.series((1-x)**R_(-1,2),x,0,nmax//2+1).removeO().subs(x,e**2*v2)
@functools.lru_cache(None)
def leg(which,m,n,der,budget):
    """h^{mn} (optionally differentiated) of particle `which` ('a' or 'b') without the factor -4 G m:
       dict {(eps-power, p, N): coeff(jets)} meaning  coeff * eps^k * d_y^N r^p"""
    J=A if which=='a' else B
    w=wt(m,n)+(1 if der==0 else 0)
    if budget<w: return {}
    rem=budget-w
    src=gam(J,rem)*(1 if m==0 else J[1][m-1])*(1 if n==0 else J[1][n-1])
    src=sp.expand(src)
    out=defaultdict(lambda: 0)
    kmax=rem//2 if der!=0 else (rem)//2
    for k in range(kmax+1):
        terms={(2*k-1,(0,0,0)): sum(src.coeff(e,j)*e**j for j in range(rem-2*k+1))}
        for _ in range(2*k+(1 if der==0 else 0)):
            new=defaultdict(lambda: 0)
            for (p,N),c in terms.items():
                dc=Dt(c,J)
                if dc!=0: new[(p,N)]+=dc
                for j in I3:
                    N2=list(N); N2[j]+=1; new[(p,tuple(N2))]+=c*J[1][j]
            terms=new
        if der in (1,2,3):
            new={}
            for (p,N),c in terms.items():
                N2=list(N); N2[der-1]+=1; new[(p,tuple(N2))]=-c
            terms=new
        for (p,N),c in terms.items():
            c=sp.expand(c*e**(2*k)/sp.factorial(2*k))
            for j in range(rem+1):
                cj=c.coeff(e,j)
                if cj!=0: out[(w+j,p,N)]+=cj
    return {k:sp.expand(v) for k,v in out.items() if sp.expand(v)!=0}
@functools.lru_cache(None)
def dpow(p,N):
    """d_y^N r^p = (-d_rho)^N |rho|^p  as {(gamma, M): rational}  (rho^M r^gamma)"""
    t={(p,(0,0,0)):sp.Integer(1)}
    for i in I3:
        for _ in range(N[i]):
            new=defaultdict(lambda: 0)
            for (g,M),c in t.items():
                if M[i]>0:
                    M2=list(M); M2[i]-=1; new[(g,tuple(M2))]+=-M[i]*c
                M2=list(M); M2[i]+=1; new[(g-2,tuple(M2))]+=-g*c
            t={k:v for k,v in new.items() if v!=0}
    return t
# ------------------------------------------------------------------ integrals (Laurent series in eta)
NLO,NHI=-3,2
def lmul(L1,L2):
    out=defaultdict(lambda: 0)
    for n1,c1 in L1.items():
        for n2,c2 in L2.items():
            if NLO<=n1+n2<=NHI: out[n1+n2]+=c1*c2
    return dict(out)
def lser(ex):
    s=sp.series(ex,eta,0,NHI+1).removeO()
    out={}
    for n in range(NLO,NHI+1):
        c=s.coeff(eta,n)
        if c!=0: out[n]=sp.simplify(sp.expand_func(c))
    return out
@functools.lru_cache(None)
def Rser(g,s):
    ex=(sp.pi**R_(3,2)*sp.gamma((g+eta+3)/2)*sp.gamma(R_(s+3,2))*sp.gamma(-(g+eta+s+3)/2)
        /(sp.gamma(-(g+eta)/2)*sp.gamma(-R_(s,2))*sp.gamma((g+eta+s+6)/2)))
    return lser(ex)
def dd_b(F,i):
    """d/dy_b^i = -d/dd_i acting on {(q,M): Laurent} meaning d^M D^(q+eta)"""
    out=defaultdict(dict)
    def add(key,L):
        cur=out[key]
        for n,c in L.items(): cur[n]=cur.get(n,0)+c
    for (q,M),L in F.items():
        if M[i]>0:
            M2=list(M); M2[i]-=1; add((q,tuple(M2)),{n:-M[i]*c for n,c in L.items()})
        M2=list(M); M2[i]+=1
        L2={}
        for n,c in L.items():
            L2[n]=L2.get(n,0)-q*c
            if n+1<=NHI: L2[n+1]=L2.get(n+1,0)-c
        add((q-2,tuple(M2)),L2)
    return {k:{n:c for n,c in L.items() if c!=0} for k,L in out.items()}
@functools.lru_cache(None)
def Iint(M,g,s):
    """int d^3x rho_a^M r_a^(g+eta) r_b^s  as {(q,Mp): Laurent}  (d^Mp D^(q+eta))"""
    if sum(M)==0: return {(g+s+3,(0,0,0)):Rser(g,s)}
    i=next(j for j in I3 if M[j]>0)
    M1=list(M); M1[i]-=1
    F=dd_b(Iint(tuple(M1),g+2,s),i)
    out=defaultdict(dict)
    for k,L in F.items():
        for n,c in L.items(): out[k][n]=out[k].get(n,0)+c
    if M[i]>=2:
        M2=list(M); M2[i]-=2
        for k,L in Iint(tuple(M2),g+2,s).items():
            for n,c in L.items(): out[k][n]=out[k].get(n,0)-(M[i]-1)*c
    # divide by (g+2+eta)
    res={}
    for k,L in out.items():
        if g+2!=0:
            inv={n:R_((-1)**n,(g+2)**(n+1)) for n in range(0,NHI-NLO+1)}
            L2=lmul(L,inv)
        else:
            L2={n-1:c for n,c in L.items() if n-1>=NLO}
        L2={n:c for n,c in L2.items() if c!=0}
        if L2: res[k]=L2
    return res
@functools.lru_cache(None)
def Iint_d(M,g,s,N):
    F=Iint(M,g,s)
    for i in I3:
        for _ in range(N[i]): F=dd_b(F,i)
    return F
# ------------------------------------------------------------------ assembly
def cubic(NMAX,log=print):
    """coefficient of G^2 m_a^2 m_b in (c^4/(32 pi G)) int calL_3:  dict {(eps-order, q, M, n): jets coeff}"""
    V=vertex3(NMAX); log('vertex terms',len(V))
    res=defaultdict(list)
    AAcache={}
    def AA(k1,k2,bud):
        key=(k1,k2,bud)
        if key not in AAcache:
            out=defaultdict(lambda: 0)
            l1=leg('a',*k1,bud); l2=leg('a',*k2,bud)
            for (e1,p1,N1),c1 in l1.items():
                for (e2,p2,N2),c2 in l2.items():
                    if e1+e2>bud: continue
                    f1=dpow(p1,N1); f2=dpow(p2,N2); cc=c1*c2
                    for (g1,M1),r1 in f1.items():
                        for (g2,M2),r2 in f2.items():
                            out[(e1+e2,g1+g2,tuple(x+y for x,y in zip(M1,M2)))]+=r1*r2*cc
            AAcache[key]={k:v for k,v in out.items()}
        return AAcache[key]
    t0=time.time()
    for iv,(c,k,u,d1,d2) in enumerate(V):
        legs=[parse(u),parse(d1),parse(d2)]
        for ib in range(3):
            kb=legs[ib]; ka=[legs[j] for j in range(3) if j!=ib]
            wb=wt(kb[0],kb[1])+(1 if kb[2]==0 else 0)
            wa=sum(wt(x[0],x[1])+(1 if x[2]==0 else 0) for x in ka)
            if wa+wb>NMAX: continue
            aa=AA(ka[0],ka[1],NMAX-wb)
            lb=leg('b',*kb,NMAX-wa)
            for (ea,g,M),ca in aa.items():
                for (eb,s,N),cb in lb.items():
                    if ea+eb>NMAX: continue
                    F=Iint_d(M,g,s,N)
                    cc=c*ca*cb
                    for (q,Mp),L in F.items():
                        for n,cn in L.items():
                            res[(ea+eb,q,Mp,n)].append(cc*cn)
        if iv%200==0: log('  vertex',iv,len(V),'%.0fs'%(time.time()-t0))
    pref=R_((-4)**3,32)/sp.pi
    out={}
    for k,lst in res.items():
        v=sp.expand(pref*sp.Add(*lst))
        if v!=0: out[k]=v
    return out
def eser(ex,n):
    """list of coefficients of eps^0..eps^n"""
    ex=sp.expand(ex); return [ex.coeff(e,k) for k in range(n+1)]
def emul(a,b):
    n=len(a)-1; return [sp.expand(sum(a[i]*b[k-i] for i in range(k+1) if a[i]!=0 and b[k-i]!=0)) for k in range(n+1)]
def seagull(NMAX):
    """coefficient of G^2 m_a^2 m_b:  part of L_b = -m_b c^2 sqrt(-g v v/c^2) quadratic in h, with h = field of a at y_b.
       returns sympy expression in jets and d (rho_a at y_b = -d), D"""
    n=NMAX-2                                   # needed order of Q (L = -sqrt(Q)/eps^2, relative order NMAX-4)
    H=sp.Matrix(4,4,lambda m,nn: lam*e**wt(m,nn)*hs(m,nn))
    et=sp.diag(-1,1,1,1); Gu=et+H
    tr2=lambda z: trunc(z,2,n)
    Gd=(et-et*H*et+(et*H*et*H*et).applyfunc(tr2)).applyfunc(tr2)
    # det(eta+H) to second order in H:  -det = 1 + tr(eta H) + [tr(eta H)^2 - tr(eta H eta H)]/2
    EH=et*H; t1=EH.trace(); t2=(EH*EH).trace()
    mdet=tr2(t1+(t1**2-t2)/2)                  # -det - 1
    sq=tr2(1+mdet/2-mdet**2/8)                 # sqrt(-g)
    g=(sq*Gd).applyfunc(tr2)
    v=B[1]
    Q=tr2(-(g[0,0]+2*e*sum(g[0,i+1]*v[i] for i in I3)+e**2*sum(g[i+1,j+1]*v[i]*v[j] for i in I3 for j in I3)))
    Q1=Q.coeff(lam,1); Q2=Q.coeff(lam,2); v2=sum(c*c for c in v); x=sp.Symbol('x')
    gm=sp.series((1-x)**R_(-1,2),x,0,n//2+1).removeO().subs(x,e**2*v2); gm3=sp.series((1-x)**R_(-3,2),x,0,n//2+1).removeO().subs(x,e**2*v2)
    L2=trunc(-Q2*gm/2,0,n)+trunc(trunc(Q1**2,0,n)*gm3/8,0,n)          # times 1/eps^2
    # fields of a at y_b as eps-series (the weight eps^w is already carried by the symbols in L2)
    @functools.lru_cache(None)
    def field(m,nn):
        l=leg('a',m,nn,None,NMAX); tot=[0]*(n+1)
        for (ek,p,N),c in l.items():
            j=ek-wt(m,nn)
            if j>n: continue
            val=sum(r*sp.Mul(*[(-dvec[i])**M[i] for i in I3])*Dn**gq for (gq,M),r in dpow(p,N).items())
            tot[j]+=-4*c*val
        return [sp.expand(z) for z in tot]
    und=[hs(m,nn) for m in range(4) for nn in range(m,4)]
    P=sp.Poly(L2,e,*und); out=[0]*(n+1)
    for mon,c in P.terms():
        k=mon[0]; ser=[sp.Integer(0)]*(n+1); ser[0]=sp.Integer(1)
        for gsym,pw in zip(und,mon[1:]):
            for _ in range(pw):
                m,nn,_d=parse(gsym); ser=emul(ser,field(m,nn))
        for j in range(n+1-k):
            if ser[j]!=0: out[k+j]+=c*ser[j]
    return sp.expand(sum(out[k]*e**(k-2) for k in range(2,n+1)))
def to_expr(res,NMAX):
    """{order: expr in jets, d, D} from the cubic dict; also returns the pole/log parts (must vanish)"""
    L=defaultdict(lambda: 0); poles=defaultdict(lambda: 0)
    for (eo,q,M,n),c in res.items():
        mon=sp.Mul(*[dvec[i]**M[i] for i in I3])*Dn**q
        if n==0: L[eo-4]+=c*mon
        elif n<0: poles[(eo-4,n)]+=c*mon
    return {k:sp.expand(v) for k,v in L.items()},{k:sp.expand(v) for k,v in poles.items()}
if __name__=='__main__':
    NMAX=int(sys.argv[1]); t0=time.time()
    res=cubic(NMAX); print('cubic done %.0fs'%(time.time()-t0),flush=True)
    Lc,poles=to_expr(res,NMAX)
    sg=seagull(NMAX); print('seagull done %.0fs'%(time.time()-t0),flush=True)
    for k,v in poles.items():
        vv=sp.simplify(v.subs(Dn,sp.sqrt(sum(c*c for c in dvec))))
        print('pole part',k,':',vv if vv==0 else 'NONZERO (%d terms)'%len(sp.Add.make_args(v)))
    out={}
    for k in range(2,NMAX-4+1,2):
        out[k]=sp.expand(Lc.get(k,0)+sg.coeff(e,k))
        print('order eps^%d: %d terms'%(k,len(sp.Add.make_args(out[k]))))
    pickle.dump(out,open(sys.argv[2],'wb'))
    if 2 in out: print('1PN pair term (coefficient of G^2 m_a^2 m_b):',sp.simplify(out[2].subs(Dn,sp.sqrt(sum(c*c for c in dvec)))))
