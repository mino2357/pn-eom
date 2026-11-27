"""O(G^2) pair terms (coefficient of G^2 m_a^2 m_b) of the harmonic-gauge Fokker Lagrangian in dimensional regularization, d = 3 + eps_d.

Differences from g2.py (three dimensions):
  * potentials:  h_b^{mu nu} = -4 G m_b ktilde sum_k eps^(2k) c_k d_t^(2k)[gamma v^mu v^nu r_b^(2k-1-eps_d)],
                 ktilde = Gamma((d-2)/2)/pi^((d-2)/2),  c_k = prod_{j<=k} 1/(2j (2j-1-eps_d))
  * Riesz formula in d dimensions; exponents r_a^(g-2 eps_d), r_b^(s-eps_d)
  * action density: trace coefficient 1/(d-1) instead of 1/2; a contracted pair of derivative indices also runs over the
    d-3 extra dimensions: represented by one extra Cartesian component ("p") with weight eps_d
All eps_d-dependence is kept as truncated Laurent series.  Result: finite part and pole part, to be multiplied by
  G_N^2 m_a^2 m_b [ktilde (l0/D)^eps_d]^2  ->  L = finite + pole * (1/eps_d - 2 ln(D qbar^(1/2)/l0)),  qbar = 4 pi exp(gamma_E).
Usage: python3 g2d.py NMAX out.pkl
"""
import sympy as sp, functools, pickle, sys, time
from collections import defaultdict
import g2
from g2 import e, lam, A, B, dvec, Dn, wt, trunc, Dt, gam, NJ
R_=sp.Rational
ep=sp.Symbol('varepsilon')
crd='txyzp'; I3=range(3); I4=range(4)
dperp=sp.Symbol('dperp')
NLO,NHI=-2,1
# ---------------------------------------------------------------- Laurent series helpers (dict power -> value)
def norm(c):
    """canonical form of a number built from rationals, pi, EulerGamma, logs"""
    return sp.expand(sp.expand_log(sp.expand_func(sp.sympify(c)),force=True))
WLO,WHI=-3,3                      # working window for the Gamma-function factors
def wmul(L1,L2):
    out={}
    for n1,c1 in L1.items():
        for n2,c2 in L2.items():
            if WLO<=n1+n2<=WHI: out[n1+n2]=out.get(n1+n2,0)+c1*c2
    return {n:sp.expand(c) for n,c in out.items() if sp.expand(c)!=0}
def wlin(a,b,inv=False):
    """series of (a + b*ep) or its inverse"""
    a=sp.sympify(a); b=sp.sympify(b)
    if not inv: return {n:c for n,c in ((0,a),(1,b)) if c!=0}
    if a==0: return {-1:1/b}
    return {n:(-b/a)**n/a for n in range(0,WHI-WLO+1)}
def wexp(c1,c2,c3):
    """exp(c1 ep + c2 ep^2 + c3 ep^3) through ep^3"""
    return {0:sp.Integer(1),1:c1,2:sp.expand(c2+c1**2/2),3:sp.expand(c3+c1*c2+c1**3/6)}
def wtrunc(L):
    return {n:norm(c) for n,c in L.items() if NLO<=n<=NHI and norm(c)!=0}
_EG=sp.EulerGamma; _L2=sp.log(2); _Z3=sp.zeta(3)
def G(z0,c,inv=False):
    """Laurent series of Gamma(z0 + c*ep) (or of its inverse), z0 integer or half-integer"""
    z0=sp.nsimplify(z0); c=sp.sympify(c); sg=-1 if inv else 1
    if z0.is_integer:
        z0=int(z0); out=wexp(sg*(-_EG*c),sg*sp.pi**2*c**2/12,sg*(-_Z3*c**3/3))          # Gamma(1+x)^(+-1)
        fac=[(j,False) for j in range(1,z0)] if z0>=1 else [(-j,True) for j in range(0,-z0+1)]
    else:
        n=int(z0-R_(1,2)); out=wexp(sg*(-_EG-2*_L2)*c,sg*sp.pi**2*c**2/4,sg*(-R_(7,3)*_Z3*c**3))
        out={k:v*sp.sqrt(sp.pi)**sg for k,v in out.items()}
        fac=[(R_(1,2)+j,False) for j in range(0,n)] if n>=0 else [(R_(1,2)-j,True) for j in range(1,-n+1)]
    for a,iv in fac: out=wmul(out,wlin(a,c,inv=(iv!=inv)))
    return out
def PIE(c):
    lp=sp.log(sp.pi); return wexp(c*lp,0,0)        # pi^(c*ep)
def lmul(L1,L2):
    out={}
    for n1,c1 in L1.items():
        for n2,c2 in L2.items():
            if NLO<=n1+n2<=NHI: out[n1+n2]=out.get(n1+n2,0)+c1*c2
    return out
def ladd(L1,L2,f=1):
    out=dict(L1)
    for n,c in L2.items(): out[n]=out.get(n,0)+f*c
    return out
ONE={0:sp.Integer(1)}
def lpoly(c0,c1):      # c0 + c1*ep
    return {k:v for k,v in ((0,sp.sympify(c0)),(1,sp.sympify(c1))) if v!=0}
@functools.lru_cache(None)
def ck(k):
    out={0:sp.Integer(1)}
    for j in range(1,k+1): out=wmul(out,{n:R_(1,2*j)*c for n,c in wlin(2*j-1,-1,inv=True).items()})
    return wtrunc(out)
# ---------------------------------------------------------------- vertex
def hs(m,n,der=None):
    m,n=min(m,n),max(m,n); return sp.Symbol('h%d%d'%(m,n)+('' if der is None else '_'+crd[der]))
def parse(sym):
    n=str(sym); return int(n[1]),int(n[2]),(crd.index(n[4]) if '_' in n else None)
def vertex3(NMAX):
    H=sp.Matrix(4,4,lambda m,n: lam*e**wt(m,n)*hs(m,n))
    dH=[[[lam*e**(wt(a,b)+(1 if m==0 else 0))*hs(a,b,m) for m in range(5)] for b in range(4)] for a in range(4)]
    et=sp.diag(-1,1,1,1); Gu=et+H; Gd=(et-et*H*et)
    trc=R_(1,2)-ep/4+ep**2/8                       # 1/(d-1) = 1/(2+ep)
    L=0
    for a in range(4):
     for b in range(4):
      for m in range(4):
       for n in range(4):
        c=trunc(Gd[a,m]*Gd[b,n]-trc*Gd[a,b]*Gd[m,n],1,NMAX)
        if c==0: continue
        for r in range(4):
         for s in range(4):
          cg=trunc(c*Gu[r,s],1,NMAX).coeff(lam,1)
          if cg==0: continue
          L+=-R_(1,2)*cg*dH[a][b][r]*dH[m][n][s]/lam**2
        c1=c.coeff(lam,1)                           # extra dimensions: eta^{pp} = 1, weight (d-3) = ep
        if c1!=0: L+=-R_(1,2)*ep*c1*dH[a][b][4]*dH[m][n][4]/lam**2
    for a in range(4):
     for b in range(4):
      g1=Gd[a,b].coeff(lam,1)
      if g1==0: continue
      s=0
      for m in range(4):
       for n in range(4):
        s+=dH[a][n][m]*dH[b][m][n]-dH[a][m][m]*dH[b][n][n]
      L+=g1*s/lam**2
    L=sp.expand(L); L=sum(L.coeff(e,k)*e**k for k in range(NMAX+1))
    und=[hs(m,n) for m in range(4) for n in range(m,4)]
    der=[hs(m,n,r) for m in range(4) for n in range(m,4) for r in range(5)]
    P=sp.Poly(L,e,*und,*der); out=[]
    for mon,c in P.terms():
        k=mon[0]; u=[und[i] for i,p in enumerate(mon[1:1+len(und)]) if p]; dd=[]
        for i,p in enumerate(mon[1+len(und):]): dd+=[der[i]]*p
        assert len(u)==1 and len(dd)==2
        cl={n:sp.expand(c).coeff(ep,n) for n in range(0,NHI+1) if sp.expand(c).coeff(ep,n)!=0}
        out.append((cl,k,u[0],dd[0],dd[1]))
    return out
# ---------------------------------------------------------------- legs
@functools.lru_cache(None)
def leg(which,m,n,der,budget):
    """dict {(eps-power, k, N): coeff(jets)}:  coeff * eps^power * c_k * d_y^N r^(2k-1-ep);  N has 4 entries (x,y,z,perp)"""
    J=A if which=='a' else B
    w=wt(m,n)+(1 if der==0 else 0)
    if budget<w: return {}
    rem=budget-w
    src=sp.expand(gam(J,rem)*(1 if m==0 else J[1][m-1])*(1 if n==0 else J[1][n-1]))
    out=defaultdict(lambda: 0)
    for k in range(rem//2+1):
        terms={(0,0,0,0): sum(src.coeff(e,j)*e**j for j in range(rem-2*k+1))}
        for _ in range(2*k+(1 if der==0 else 0)):
            new=defaultdict(lambda: 0)
            for N,c in terms.items():
                dc=Dt(c,J)
                if dc!=0: new[N]+=dc
                for j in I3:
                    N2=list(N); N2[j]+=1; new[tuple(N2)]+=c*J[1][j]
            terms=new
        if der in (1,2,3,4):
            new={}
            for N,c in terms.items():
                N2=list(N); N2[der-1]+=1; new[tuple(N2)]=-c
            terms=new
        for N,c in terms.items():
            c=sp.expand(c*e**(2*k))
            for j in range(rem+1):
                cj=c.coeff(e,j)
                if cj!=0: out[(w+j,k,N)]+=cj
    return {key:sp.expand(v) for key,v in out.items() if sp.expand(v)!=0}
@functools.lru_cache(None)
def dpow(k,N):
    """d_y^N r^(2k-1-ep) = (-d_rho)^N r^p  as {(g, M): Laurent}   (rho^M r^(g-ep), M with 4 entries)"""
    t={(2*k-1,(0,0,0,0)):ONE}
    for i in I4:
        for _ in range(N[i]):
            new={}
            for (g,M),c in t.items():
                if M[i]>0:
                    M2=list(M); M2[i]-=1; key=(g,tuple(M2)); new[key]=ladd(new.get(key,{}),c,-M[i])
                M2=list(M); M2[i]+=1; key=(g-2,tuple(M2)); new[key]=ladd(new.get(key,{}),lmul(c,lpoly(-g,1)))     # -(g-ep)
            t={kk:{n:v for n,v in L.items() if v!=0} for kk,L in new.items()}
    return t
# ---------------------------------------------------------------- integrals
@functools.lru_cache(None)
def Rser(g,s):
    """int d^dx r_a^(g-2ep) r_b^(s-ep) = Rser * D^(g+s+3-2ep)"""
    out={0:sp.pi**R_(3,2)*sp.gamma(R_(s+3,2))}
    for f in (PIE(R_(1,2)),G(R_(g+3,2),-R_(1,2)),G(-R_(g+s+3,2),1),G(-R_(g,2),1,inv=True),G(-R_(s,2),R_(1,2),inv=True),G(R_(g+s+6,2),-R_(1,2),inv=True)):
        out=wmul(out,f)
    return wtrunc(out)
def dd_b(F,i):
    """d/dy_b^i acting on {(q,M): Laurent} meaning d^M D^(q-2ep)"""
    out={}
    for (q,M),L in F.items():
        if M[i]>0:
            M2=list(M); M2[i]-=1; key=(q,tuple(M2)); out[key]=ladd(out.get(key,{}),L,-M[i])
        M2=list(M); M2[i]+=1; key=(q-2,tuple(M2)); out[key]=ladd(out.get(key,{}),lmul(L,lpoly(-q,2)))
    return {k:{n:c for n,c in L.items() if c!=0} for k,L in out.items()}
@functools.lru_cache(None)
def Iint(M,g,s):
    """int d^dx rho_a^M r_a^(g-2ep) r_b^(s-ep)  as {(q,Mp): Laurent}"""
    if sum(M)==0: return {(g+s+3,(0,0,0,0)):Rser(g,s)}
    i=next(j for j in I4 if M[j]>0)
    M1=list(M); M1[i]-=1
    out=dd_b(Iint(tuple(M1),g+2,s),i)
    if M[i]>=2:
        M2=list(M); M2[i]-=2
        for k,L in Iint(tuple(M2),g+2,s).items(): out[k]=ladd(out.get(k,{}),L,-(M[i]-1))
    res={}
    for k,L in out.items():
        if g+2!=0: L2=lmul(L,{n:R_(2**n,(g+2)**(n+1)) for n in range(0,NHI-NLO+1)})      # 1/(g+2-2ep)
        else: L2={n-1:-c/2 for n,c in L.items() if n-1>=NLO}
        L2={n:norm(c) for n,c in L2.items() if c!=0}
        L2={n:c for n,c in L2.items() if c!=0}
        if L2: res[k]=L2
    return res
@functools.lru_cache(None)
def Iint_d(M,g,s,N):
    F=Iint(M,g,s)
    for i in I4:
        for _ in range(N[i]): F=dd_b(F,i)
    return {k:L for k,L in F.items() if k[1][3]==0}          # d_perp = 0 at the end
# ---------------------------------------------------------------- assembly
def cubic(NMAX,log=print):
    V=vertex3(NMAX); log('vertex terms',len(V))
    res=defaultdict(list); AAcache={}
    def AA(k1,k2,bud):
        key=(k1,k2,bud)
        if key not in AAcache:
            out={}
            l1=leg('a',*k1,bud); l2=leg('a',*k2,bud)
            for (e1,ka,N1),c1 in l1.items():
                for (e2,kb,N2),c2 in l2.items():
                    if e1+e2>bud: continue
                    cc=c1*c2; ckk=lmul(ck(ka),ck(kb))
                    for (g1,M1),r1 in dpow(ka,N1).items():
                        for (g2_,M2),r2 in dpow(kb,N2).items():
                            kk=(e1+e2,g1+g2_,tuple(x+y for x,y in zip(M1,M2)))
                            fac=lmul(lmul(r1,r2),ckk); cur=out.setdefault(kk,{})
                            for n,cn in fac.items(): cur[n]=cur.get(n,0)+cn*cc
            AAcache[key]=out
        return AAcache[key]
    t0=time.time()
    for iv,(cl,k,u,d1,d2) in enumerate(V):
        legs=[parse(u),parse(d1),parse(d2)]
        for ib in range(3):
            kb=legs[ib]; ka=[legs[j] for j in range(3) if j!=ib]
            wb=wt(kb[0],kb[1])+(1 if kb[2]==0 else 0)
            wa=sum(wt(x[0],x[1])+(1 if x[2]==0 else 0) for x in ka)
            if wa+wb>NMAX: continue
            aa=AA(ka[0],ka[1],NMAX-wb); lb=leg('b',*kb,NMAX-wa)
            for (ea,g,M),La in aa.items():
                for (eb,kbk,N),cb in lb.items():
                    if ea+eb>NMAX: continue
                    num0=lmul(cl,ck(kbk))
                    for (q,Mp),Li in Iint_d(M,g,2*kbk-1,N).items():
                        num=lmul(num0,Li)
                        for n1,c1 in La.items():
                            for n2,c2 in num.items():
                                if NLO<=n1+n2<=0: res[(ea+eb,q,Mp[:3],n1+n2)].append(c1*cb*c2)
                                if n1<=-2 or n2<=-2: raise RuntimeError('double pole in a factor: raise NHI')
        if iv%100==0: log('  vertex',iv,len(V),'%.0fs'%(time.time()-t0))
    # overall factor: (-4)^3/(32 pi) * ktilde (the third leg; ktilde^2 is factored out)
    kt=wtrunc(wmul(wmul(G(R_(1,2),R_(1,2)),PIE(-R_(1,2))),{0:1/sp.sqrt(sp.pi)})); pref={n:R_((-4)**3,32)/sp.pi*c for n,c in kt.items()}
    acc=defaultdict(dict)
    for (eo,q,M,n),lst in res.items(): acc[(eo,q,M)][n]=sp.Add(*lst)
    out={}
    for key,L in acc.items():
        L2=lmul(L,pref)
        for n,c in L2.items():
            if n<=0:
                c=sp.expand(sp.expand_log(c,force=True))
                if c!=0: out[key+(n,)]=c
    return out
def to_expr(res):
    L=defaultdict(lambda: 0)
    for (eo,q,M,n),c in res.items(): L[(eo-4,n)]+=c*sp.Mul(*[dvec[i]**M[i] for i in I3])*Dn**q
    return {k:sp.expand(v) for k,v in L.items()}
if __name__=='__main__':
    NMAX=int(sys.argv[1]); t0=time.time()
    res=cubic(NMAX); print('cubic done %.0fs'%(time.time()-t0),flush=True)
    Lc=to_expr(res)
    sg=g2.seagull(NMAX); print('seagull done %.0fs'%(time.time()-t0),flush=True)
    out={'finite':{},'pole':{}}
    for (k,n),v in sorted(Lc.items()):
        if n<0: print('order eps^%d, pole 1/ep^%d: %d terms'%(k,-n,len(sp.Add.make_args(v))))
    for k in range(2,NMAX-4+1,2):
        out['finite'][k]=sp.expand(Lc.get((k,0),0)+sg.coeff(e,k)); out['pole'][k]=Lc.get((k,-1),sp.Integer(0))
        assert Lc.get((k,-2),0)==0
        print('order eps^%d: finite part %d terms, pole part %d terms'%(k,len(sp.Add.make_args(out['finite'][k])),len(sp.Add.make_args(out['pole'][k]))))
    pickle.dump(out,open(sys.argv[2],'wb'))
