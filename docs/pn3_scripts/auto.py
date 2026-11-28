"""Automatic tree-level Fokker action in momentum space: static sectors (docs/fokker_3pn.md section 16).

Nothing here is specific to a sector or to an order:
  * vertices of any order are generated from the definition of the gauge-fixed action density (gothic variables, harmonic gauge)
        L = -1/2 (N_am N_bn - cd N_ab N_mn) G^rs d_r h^ab d_s h^mn + N_ab (d_m h^an d_n h^bm - d_m h^am d_n h^bn),
        G = eta + h,   N = G^-1 = sum_k (-1)^k (h eta)^k-chains,   cd = 1/(d-1),
    written with matrix chains:   N_am N_bn B^ab C^mn = tr(B N C N),   N_ab N_mn B^ab C^mn = tr(N B) tr(N C);
  * world-line vertices of any order are generated from  L_P = -m sqrt(-g_mn U^m U^n),  g_mn = det(1 + h eta)^cd N_mn;
  * the higher-order fields are generated from the field equation  h = -Delta^-1 INV(S),  S = dL_field/dh + 32 pi G dL_matter/dh,
    INV(X) = X - eta tr(X)/2;
  * the Lagrangian of a sector G^n m_a^Na m_b^Nb is the action evaluated on the truncated field h_1 + ... + h_kmax, order G^n
    (stationarity: kmax = ceil(n/2) suffices; a larger kmax must give the same value), with the factor 1/(multiplicity)! of identical fields
    as the only combinatorial rule.
Coefficients are elements of a polynomial ring over Q (generators: scalar products of the momenta, inverse propagators, cd, d, pi), so a
symbol that is not declared cannot enter a coefficient.  Conventions: G = 1, h_1 = -4 m u T T, u <-> 4 pi/k^2, T = (1, 0); every vertex
has exactly two derivatives, d_j -> i k_j, so every field vertex carries (i)^2 = -1 (static case)."""
import itertools, math, sympy as sp, mpmath as mp
from sympy import QQ
from sympy.polys.rings import ring
import kite as KT
class Vec:
    def __init__(s,t,sp_): s.t=t; s.s={k:v for k,v in sp_.items() if v!=0}
class Field:
    def __init__(s,terms,eta,kap,emis,absorb,order,content):
        s.terms=terms; s.eta=eta; s.kap=kap; s.emis=emis; s.absorb=absorb; s.order=order; s.content=content
def set_partitions(items):
    if not items: yield []; return
    first,rest=items[0],items[1:]
    for part in set_partitions(rest):
        for i in range(len(part)): yield part[:i]+[[first]+part[i]]+part[i+1:]
        yield [[first]]+part
class Engine:
    def __init__(s,nb):
        s.nb=nb; mom=['m%d'%i for i in range(nb)]+['e1','e2']; names=[]; s.dn={}
        for i,x in enumerate(mom):
            for y in mom[i:]:
                if x==y and x in ('e1','e2'): continue
                names.append(x+'.'+y); s.dn[(x,y)]=s.dn[(y,x)]=x+'.'+y
        names+=['E1t','E2t','cd','dd','pi']+['I%d'%m for m in range(1,2**nb)]
        s.names=names; R,*gens=ring([sp.Symbol(n) for n in names],QQ); s.R=R; s.g=dict(zip(names,gens)); s.idx={n:i for i,n in enumerate(names)}
        s.half=R.ground_new(QQ(1,2)); s.T=Vec(R.one,{}); s.zero=R.zero
    # ------------------------------------------------------------------ tensor algebra
    def mdot(s,X,Y):
        r=-X.t*Y.t
        for n1,c1 in X.s.items():
            for n2,c2 in Y.s.items(): r+=c1*c2*s.g[s.dn[(n1,n2)]]
        return r
    def chain(s,A,fs,B):
        """A . f1 . f2 ... fk . B  (indices contracted with eta)"""
        if not fs: return s.mdot(A,B)
        f,rest=fs[0],fs[1:]; tot=s.zero
        for c,X,Y in f.terms: tot+=c*s.half*(s.mdot(A,X)*s.chain(Y,rest,B)+s.mdot(A,Y)*s.chain(X,rest,B))
        if f.eta!=0: tot+=f.eta*s.chain(A,rest,B)
        return tot
    def tr(s,fs):
        if not fs: return s.g['dd']+1
        f,rest=fs[0],fs[1:]; tot=s.zero
        for c,X,Y in f.terms: tot+=c*s.half*(s.chain(Y,rest,X)+s.chain(X,rest,Y))
        if f.eta!=0: tot+=f.eta*s.tr(rest)
        return tot
    def dvec(s,f): return Vec(s.zero,{'m%d'%i:s.R(c) for i,c in enumerate(f.kap) if c!=0})
    # ------------------------------------------------------------------ vertices of any order
    def ML(s,fs):
        """multilinear field vertex: coefficient of eps_1...eps_n in the action density evaluated on sum eps_i f_i (all assignments of the fields to the slots)"""
        n=len(fs); tot=s.zero; D=[s.dvec(f) for f in fs]; perms=itertools.permutations; cd=s.g['cd']
        for b in range(n):
            for c in range(n):
                if b==c: continue
                rest=[i for i in range(n) if i not in (b,c)]
                for assign in itertools.product((0,1,2),repeat=len(rest)):
                    E=[r for r,a in zip(rest,assign) if a==2]
                    if len(E)>1: continue
                    S1=[r for r,a in zip(rest,assign) if a==0]; S2=[r for r,a in zip(rest,assign) if a==1]
                    dfac=s.mdot(D[b],D[c]) if not E else s.chain(D[b],[fs[E[0]]],D[c])
                    if dfac==0: continue
                    t1=s.zero
                    for o1 in perms(S1):
                        for o2 in perms(S2): t1+=s.tr([fs[b]]+[fs[i] for i in o2]+[fs[c]]+[fs[i] for i in o1])
                    ta=sum((s.tr([fs[b]]+[fs[i] for i in o]) for o in perms(S1)),s.zero); tb=sum((s.tr([fs[c]]+[fs[i] for i in o]) for o in perms(S2)),s.zero)
                    tot+=(-1)**(len(S1)+len(S2))*dfac*s.half*(cd*ta*tb-t1)
                sg=(-1)**len(rest)
                for o in perms(rest):
                    mid=[fs[i] for i in o]
                    tot+=sg*(s.chain(D[b],[fs[c]]+mid+[fs[b]],D[c])-s.chain(D[b],[fs[b]]+mid+[fs[c]],D[c]))
        return -tot
    def MLP(s,fs):
        """multilinear world-line vertex (static, per unit mass): coefficient of eps_1...eps_n in -sqrt(-g_00)"""
        n=len(fs); idx=list(range(n)); perms=itertools.permutations; cd=s.g['cd']; T=s.T
        A={(): s.R.one}; lnD={}
        for k in range(1,n+1):
            for S in itertools.combinations(idx,k):
                A[S]=(-1)**(k+1)*sum((s.chain(T,[fs[i] for i in o],T) for o in perms(S)),s.zero)
                lnD[S]=(-1)**(k+1)*sum((s.tr([fs[i] for i in o]) for o in perms(S)),s.zero)*s.R.ground_new(QQ(1,k))
        def series(x,coef):       # sum over set partitions of prod x[block] * coef(number of blocks)
            out={(): s.R.one}
            for k in range(1,n+1):
                for S in itertools.combinations(idx,k):
                    v=s.zero
                    for part in set_partitions(list(S)):
                        term=coef(len(part))
                        for blk in part: term=term*x[tuple(sorted(blk))]
                        v+=term
                    out[S]=v
            return out
        det=series({S:cd*v for S,v in lnD.items()},lambda j: s.R.one)                 # exp(cd tr ln(1+H))
        F={}
        for k in range(0,n+1):
            for S in itertools.combinations(idx,k):
                v=s.zero
                for j in range(0,k+1):
                    for S1 in itertools.combinations(S,j):
                        S2=tuple(i for i in S if i not in S1); v+=A[S1]*det[S2]
                F[S]=v
        def binom(j):
            c=QQ(1)
            for i in range(j): c=c*(QQ(1,2)-i)
            return s.R.ground_new(c)
        X={S:v for S,v in F.items() if S}
        return -series(X,binom)[tuple(idx)]
    # ------------------------------------------------------------------ fields
    def unit(s,i): return tuple(1 if j==i else 0 for j in range(s.nb))
    def prop(s,bases): return s.g['I%d'%sum(1<<i for i in bases)]
    def h1(s,P,i):
        return Field([(-16*s.g['pi']*s.prop([i]),s.T,s.T)],s.zero,s.unit(i),{i:P},[],1,(1,0) if P=='a' else (0,1))
    def test(s,kap): return Field([(s.R.one,Vec(s.g['E1t'],{'e1':s.R.one}),Vec(s.g['E2t'],{'e2':s.R.one}))],s.zero,kap,{},[],0,(0,0))
    def from_source(s,form,pr,kap,emis,absorb,order,content):
        """field -Delta^-1 INV(S) from the bilinear form S(E) = S_kl E1^k E2^l"""
        E1={s.idx['E1t']:'t'}; E2={s.idx['E2t']:'t'}
        for i in range(s.nb): E1[s.idx[s.dn[('e1','m%d'%i)]]]='m%d'%i; E2[s.idx[s.dn[('e2','m%d'%i)]]]='m%d'%i
        ie=s.idx[s.dn[('e1','e2')]]; acc={}; ceta=s.zero
        for mon,cf in form.terms():
            mon=list(mon)
            if mon[ie]:
                assert mon[ie]==1; mon[ie]=0; t=s.R.term_new(tuple(mon),cf); ceta+=t; acc[('t','t')]=acc.get(('t','t'),s.zero)+t; continue     # e1.e2 = eta(E1,E2) + E1t E2t
            p=[j for j in E1 if mon[j]]; q=[j for j in E2 if mon[j]]; assert len(p)==1 and len(q)==1 and mon[p[0]]==1 and mon[q[0]]==1, 'not bilinear in the test tensor'
            mon[p[0]]=0; mon[q[0]]=0; key=(E1[p[0]],E2[q[0]]); acc[key]=acc.get(key,s.zero)+s.R.term_new(tuple(mon),cf)
        vec=lambda k: Vec(-s.R.one,{}) if k=='t' else Vec(s.zero,{k:s.R.one})          # E -> E.t is the covector (-1; 0)
        terms=[(c,vec(kp),vec(kq)) for (kp,kq),c in acc.items() if c!=0]
        trS=sum((c*s.mdot(P,Q) for c,P,Q in terms),s.zero)+ceta*(s.g['dd']+1)
        return Field([(pr*c,P,Q) for c,P,Q in terms],pr*(ceta-s.half*trS),kap,emis,absorb,order,content)     # -Delta^-1 -> +1/l^2
    def h2(s,P,Q,i,j):
        """second-order field of the pair (P at base i, Q at base j): list of variants (field vertex; world-line vertices)"""
        cont=tuple(x+y for x,y in zip((1,0) if P=='a' else (0,1),(1,0) if Q=='a' else (0,1)))
        fi,fj=s.h1(P,i),s.h1(Q,j); kap=tuple(x+y for x,y in zip(s.unit(i),s.unit(j))); mult=s.half if P==Q else s.R.one
        out=[s.from_source(mult*s.ML([fi,fj,s.test(tuple(-x for x in kap))]),s.prop([i,j]),kap,{i:P,j:Q},[],2,cont)]
        if P!=Q:    # world-line of P absorbs the field of Q and emits with momentum m_i; and the converse.  (P = Q: self-field, scaleless.)
            out.append(s.from_source(32*s.g['pi']*s.MLP([fj,s.test(None)]),s.prop([i]),s.unit(i),{i:P,j:Q},[(P,s.unit(j))],2,cont))
            out.append(s.from_source(32*s.g['pi']*s.MLP([fi,s.test(None)]),s.prop([j]),s.unit(j),{i:P,j:Q},[(Q,s.unit(i))],2,cont))
        return out
# ---------------------------------------------------------------------- integration (up to two loops) and Fourier transform
FAM={0:{},1:{'J1':(0,1),'J2':(-1,1)},2:{'J1':(0,1,0),'J2':(0,0,1),'J3':(-1,1,0),'J4':(-1,0,1),'J5':(0,1,-1)}}
def integrate(E,ex,emis,absorb,c0,deltas,dps=120):
    """int over the base momenta of ex * prod exp(-i k.y) -> list over deltas of (coefficient, power of r at d = 3) with d = 3 + delta.
       emis: base -> particle;  absorb: list of (particle, momentum vector);  c0: momentum conservation at the final field vertex (or None)"""
    nb=E.nb; mp.mp.dps=dps
    if ex==0: return [mp.mpf(0)]*len(deltas),None
    Pa=[0]*nb
    for i,P in emis.items():
        if P=='a': Pa[i]+=1
    for P,kv in absorb:
        if P=='a': Pa=[x-y for x,y in zip(Pa,kv)]
    L=nb-1-(1 if c0 is not None else 0)
    masks=sorted({int(E.names[j][1:]) for mon,_ in ex.terms() for j in range(len(mon)) if mon[j] and E.names[j].startswith('I')})
    form={m:[(m>>i)&1 for i in range(nb)] for m in masks}
    fixed=([list(c0)] if c0 is not None else [])+[Pa]; rhs0=([[0]*(L+1)] if c0 is not None else [])+[[1]+[0]*L]
    fam=FAM[L]; sol=None
    for picks in itertools.permutations(masks,L):
        for slots in itertools.permutations(list(fam),L):
            for signs in itertools.product((1,-1),repeat=L):
                A=sp.Matrix(fixed+[form[m] for m in picks])
                if A.det()==0: continue
                X=A.inv()*sp.Matrix(rhs0+[[sg*x for x in fam[sl]] for sl,sg in zip(slots,signs)])        # base momenta in the coordinates (p, k, q)
                ok=True; where={}
                for m in masks:
                    v=tuple((sp.Matrix([form[m]])*X))
                    hit=[nm for nm,f in fam.items() if v==tuple(f) or v==tuple(-x for x in f)]
                    if hit: where[m]=hit[0]
                    elif v in ((1,)+(0,)*L,(-1,)+(0,)*L): where[m]='ip2'
                    else: ok=False; break
                if ok: sol=(X,where); break
            if sol: break
        if sol: break
    if sol is None:
        if sp.Matrix(fixed+[form[m] for m in masks]).rank()<nb: return [mp.mpf(0)]*len(deltas),None       # a loop momentum without propagator: scaleless
        raise NotImplementedError('no routing into the %d-loop family for the propagators %s'%(L,masks))
    X,where=sol
    names2=['D%d'%i for i in range(1,6)]+['J%d'%i for i in range(1,6)]+['p2','ip2','cd','dd','pi']
    R2,*g2_=ring([sp.Symbol(n) for n in names2],QQ); G=dict(zip(names2,g2_)); h=R2.ground_new(QQ(1,2))
    if L==2: dots={(0,0):G['p2'],(1,1):G['D1'],(2,2):G['D2'],(0,1):h*(G['D1']+G['p2']-G['D3']),(0,2):h*(G['D2']+G['p2']-G['D4']),(1,2):h*(G['D1']+G['D2']-G['D5'])}
    elif L==1: dots={(0,0):G['p2'],(1,1):G['D1'],(0,1):h*(G['D1']+G['p2']-G['D2'])}
    else: dots={(0,0):G['p2']}
    img={}
    for j,nm in enumerate(E.names):
        if nm in ('cd','dd','pi'): img[j]=G[nm]
        elif nm.startswith('I'): img[j]=G[where[int(nm[1:])]] if int(nm[1:]) in where else None
        elif '.' in nm and 'e' not in nm:
            a,b=[int(x[1:]) for x in nm.split('.')]; v=R2.zero
            for u in range(L+1):
                for w_ in range(L+1):
                    cf=X[a,u]*X[b,w_]
                    if cf!=0: v+=R2.ground_new(QQ(cf.p,cf.q))*dots[(min(u,w_),max(u,w_))]
            img[j]=v
        else: img[j]=None
    tot=R2.zero
    for mon,cf in ex.terms():
        t=R2.ground_new(cf)
        for j,e_ in enumerate(mon):
            if e_:
                assert img[j] is not None, 'unexpected generator '+E.names[j]
                t=t*img[j]**e_
        tot+=t
    # reduction to Gamma functions, Fourier transform  int_p e^{-ip.r} (p2)^(-mu) = Gamma(d/2-mu) / (4^mu pi^(d/2) Gamma(mu)) r^(2mu-d)
    d=KT.d; out=[]; cache={}; power=None
    def loopval(idx,dv):
        key=(idx,dv)
        if key not in cache:
            ex_=KT.kite(*idx) if L==2 else (KT.G(*idx) if L==1 else sp.Integer(1))
            cache[key]=mp.mpf(str(sp.N(sp.sympify(ex_).subs(d,dv),dps))) if ex_!=0 else mp.mpf(0)      # via a string: no double-precision detour
        return cache[key]
    vals=[mp.mpf(0)]*len(deltas)
    for mon,cf in tot.terms():
        nl={0:0,1:2,2:5}[L]                                                                       # number of lines of the family
        Dp=mon[0:5]; Jp=mon[5:10]; pe=mon[10]-mon[11]; idx=tuple(Jp[i]-Dp[i] for i in range(nl))
        assert all(mon[i]==0 and mon[5+i]==0 for i in range(nl,5))
        for n_,dl in enumerate(deltas):
            dv=sp.Integer(3)+dl; lv=loopval(idx,dv)
            if lv==0: continue
            dm=mp.mpf(3)+mp.mpf(sp.Rational(dl).p)/mp.mpf(sp.Rational(dl).q)
            mu=-(L*dm/2-sum(idx)+pe)
            if abs(mu-mp.nint(mu))<mp.mpf(10)**(-dps//2) and mu<=0.5: continue                     # polynomial in p: no term at r != 0
            ft=mp.gamma(dm/2-mu)/(mp.mpf(4)**mu*mp.pi**(dm/2)*mp.gamma(mu))
            meas=(mp.pi**(dm/2)/(2*mp.pi)**dm)**L
            coef=mp.mpf(cf.numerator)/mp.mpf(cf.denominator)*(1/(dm-1))**mon[12]*dm**mon[13]*mp.pi**mon[14]
            vals[n_]+=coef*lv*meas*ft
            pw=2*(-(L*sp.Rational(3,2)-sum(idx)+pe))-3
            assert power in (None,pw), 'terms with different powers of r'; power=pw
    return vals,power
def integrate_ibp(E,ex,emis,absorb,c0,deltas,dps=120,verbose=False):
    """the same as integrate(), for any number of loops: the propagators of the term itself (completed by auxiliary forms) are used as the
       family, the integrals are reduced by integration by parts and the masters evaluated by nested one-loop integrals (ibp.py)"""
    import ibp; from fractions import Fraction as Fr
    nb=E.nb; mp.mp.dps=dps
    if ex==0: return [mp.mpf(0)]*len(deltas),None
    Pa=[0]*nb
    for i,P in emis.items():
        if P=='a': Pa[i]+=1
    for P,kv in absorb:
        if P=='a': Pa=[x-y for x,y in zip(Pa,kv)]
    # base momenta in terms of p and of L of the base momenta (the loop momenta): solve  c0.m = 0,  Pa.m = p
    eqs=([list(map(Fr,c0))+[Fr(0)]] if c0 is not None else [])+[list(map(Fr,Pa))+[Fr(1)]]; piv=[]
    for r in range(len(eqs)):
        c=next(c for c in range(nb) if eqs[r][c]!=0 and c not in piv); pv=eqs[r][c]; eqs[r]=[x/pv for x in eqs[r]]
        for r2 in range(len(eqs)):
            if r2!=r and eqs[r2][c]!=0:
                f=eqs[r2][c]; eqs[r2]=[x-f*y for x,y in zip(eqs[r2],eqs[r])]
        piv.append(c)
    loops=[i for i in range(nb) if i not in piv]; L=len(loops); X={}
    for i in loops: X[i]=tuple([Fr(0)]+[Fr(int(i==l)) for l in loops])
    for r,c in enumerate(piv): X[c]=tuple([eqs[r][nb]]+[-eqs[r][l] for l in loops])
    assert all(x.denominator==1 for v in X.values() for x in v); X={i:tuple(int(x) for x in v) for i,v in X.items()}
    iI=[j for j,nm in enumerate(E.names) if nm.startswith('I')]; iD=[j for j,nm in enumerate(E.names) if '.' in nm and 'e' not in nm]
    masks=sorted({int(E.names[j][1:]) for mon,_ in ex.terms() for j in iI if mon[j]})
    norm=lambda v: v if next(x for x in v if x!=0)>0 else tuple(-x for x in v)
    fvec={m:norm(tuple(sum(X[i][k] for i in range(nb) if (m>>i)&1) for k in range(L+1))) for m in masks}
    lines=[]
    for m in masks:
        v=fvec[m]; assert any(v), 'propagator with zero momentum'
        if any(v[1:]) and v not in lines: lines.append(v)
        elif not any(v[1:]): assert abs(v[0])==1
    forms=list(lines); N=L*(L+1)//2+L
    quad=lambda c: [c[u]*c[v]*(1 if u==v else 2) for u in range(L+1) for v in range(u,L+1) if (u,v)!=(0,0)]
    assert ibp._rank([quad(c) for c in forms])==len(forms) if forms else True, 'linearly dependent propagators'
    cands=sorted((v for v in itertools.product((-1,0,1),repeat=L+1) if any(v[1:]) and norm(v)==v),key=lambda v: (sum(map(abs,v)),v))
    for v in cands:                                             # auxiliary forms (numerators only) completing the family
        if len(forms)==N: break
        if ibp._rank([quad(c) for c in forms+[v]])==len(forms)+1: forms.append(v)
    fam=ibp.Family(forms,L) if L>0 else None
    # integrand -> {index vector: [coefficient at each delta]}
    names3=['D%d'%j for j in range(N)]+['J%d'%j for j in range(len(lines))]+['cd','dd','pi']
    R3,*g3=ring([sp.Symbol(n) for n in names3],QQ) ; G=dict(zip(names3,g3)); img={}
    for j,nm in enumerate(E.names):
        if nm in ('cd','dd','pi'): img[j]=G[nm]
        elif j in iI:
            m=int(nm[1:]); img[j]=(G['J%d'%lines.index(fvec[m])] if (m in fvec and any(fvec[m][1:])) else R3.one) if m in fvec else None
        elif j in iD:
            a_,b_=[int(x[1:]) for x in nm.split('.')]
            if L>0:
                w,w0=fam.dot(X[a_],X[b_]); v=R3.ground_new(QQ(w0.numerator,w0.denominator))
                for k in range(N):
                    if w[k]!=0: v+=R3.ground_new(QQ(w[k].numerator,w[k].denominator))*G['D%d'%k]
            else: v=R3.ground_new(QQ(X[a_][0]*X[b_][0]))
            img[j]=v
        else: img[j]=None
    tot=R3.zero; dim=None
    for mon,cf in ex.terms():
        t=R3.ground_new(cf); dm_=2*sum(mon[j] for j in iD)-2*sum(mon[j] for j in iI)
        assert dim in (None,dm_), 'terms of different dimension'; dim=dm_
        for j,e_ in enumerate(mon):
            if e_:
                assert img[j] is not None, 'unexpected generator '+E.names[j]
                t=t*img[j]**e_
        tot+=t
    terms={}
    for mon,cf in tot.terms():
        a=tuple((mon[N+lines.index(f)] if f in lines else 0)-mon[j] for j,f in enumerate(forms)); terms.setdefault(a,[]).append((cf,mon[-3],mon[-2],mon[-1]))
    vals=[]; nl=len(lines)
    for dl in deltas:
        d=Fr(3)+Fr(dl.p,dl.q); dm=mp.mpf(d.numerator)/mp.mpf(d.denominator)
        iv=ibp.reduce(fam,list(terms),d,tuple(range(nl)),dps,verbose=verbose and dl==deltas[0]) if L>0 else {(): mp.mpf(1)}
        mu=-(L*dm/2+mp.mpf(dim)/2); acc=mp.mpf(0)
        if not (abs(mu-mp.nint(mu))<mp.mpf(10)**(-dps//2) and mu<=0.5):                     # otherwise polynomial in p: no term at r != 0
            ft=mp.gamma(dm/2-mu)/(mp.mpf(4)**mu*mp.pi**(dm/2)*mp.gamma(mu)); meas=(mp.pi**(dm/2)/(2*mp.pi)**dm)**L
            for a,cs in terms.items():
                if a not in iv: continue
                acc+=sum(mp.mpf(cf.numerator)/mp.mpf(cf.denominator)*(1/(dm-1))**e1*dm**e2*mp.pi**e3 for cf,e1,e2,e3 in cs)*iv[a]*meas*ft
        vals.append(acc)
    return vals,sp.Integer(-(L*3+dim)-3)
# ---------------------------------------------------------------------- sectors
def content_of(sp_): return {'a':(1,0),'b':(0,1),'aa':(2,0),'ab':(1,1),'bb':(0,2)}[sp_]
SPECIES=[('a',1),('b',1),('aa',2),('ab',2),('bb',2)]
def static_sector(Na,Nb,kmax=None,deltas=(sp.Rational(1,10**30),sp.Rational(2,10**30),sp.Rational(3,10**30)),verbose=False,method='ibp'):
    """coefficient of G^n m_a^Na m_b^Nb / r^n (n = Na + Nb - 1) of the static Fokker Lagrangian; returns (finite part, simple pole, double pole)"""
    mp.mp.dps=120; n=Na+Nb-1; kmax=kmax or math.ceil(n/2); species=[x for x in SPECIES if x[1]<=kmax]
    total=[mp.mpf(0)]*len(deltas); log=[]
    def multisets(order_sum,cont):
        for m in range(1,order_sum+1):
            for ms in itertools.combinations_with_replacement(species,m):
                if sum(o for _,o in ms)==order_sum and tuple(sum(content_of(x)[t] for x,_ in ms) for t in (0,1))==cont: yield ms
    def run(ms,W):
        nb=sum(o for _,o in ms); E=Engine(nb); off=0; variants=[]
        for name,o in ms:
            if o==1: variants.append([E.h1(name,off)])
            else: variants.append(E.h2(name[0],name[1],off,off+1))
            off+=o
        sym=sp.Integer(1)
        for x in set(ms): sym*=sp.factorial(ms.count(x))
        acc=[mp.mpf(0)]*len(deltas); pw=None
        for fs in itertools.product(*variants):
            emis={}; absorb=[]
            for f in fs: emis.update(f.emis); absorb+=f.absorb
            if W is None:
                ex=E.ML(list(fs)); c0=tuple(sum(f.kap[i] for f in fs) for i in range(nb)); pref=mp.mpf(1)/(32*mp.pi)
            else:
                ex=E.MLP(list(fs)); c0=None; pref=mp.mpf(1); absorb=absorb+[(W,f.kap) for f in fs]
            v,p_=(integrate_ibp if method=='ibp' else integrate)(E,ex,emis,absorb,c0,deltas)
            if p_ is not None: assert p_==-n, ('power of r',p_); pw=p_
            acc=[a+pref*x/mp.mpf(int(sym)) for a,x in zip(acc,v)]
        return acc
    for ms in multisets(n+1,(Na,Nb)):                         # field vertex: orders sum to n + 1
        if len(ms)<2: continue
        v=run(ms,None); total=[t+x for t,x in zip(total,v)]; log.append(('field vertex',[x for x,_ in ms],v))
    for W in ('a','b'):                                       # world-line of W: orders sum to n, content + W
        cont=(Na-(W=='a'),Nb-(W=='b'))
        if min(cont)<0: continue
        for ms in multisets(n,cont):
            if any(x==W for x,_ in ms): continue              # first-order self-field on its own world-line: scaleless
            v=run(ms,W); total=[t+x for t,x in zip(total,v)]; log.append(('world-line '+W,[x for x,_ in ms],v))
    M=mp.matrix([[mp.mpf(1)/j**2,mp.mpf(1)/j,1] for j in (1,2,3)]); solv=mp.lu_solve(M,mp.matrix([[t] for t in total])); dl=mp.mpf(deltas[0].p)/mp.mpf(deltas[0].q)
    if verbose:
        for kind,ms,v in log:
            sv=mp.lu_solve(M,mp.matrix([[t] for t in v]))
            print(f'   {kind:13s} {"+".join(ms):12s} finite {mp.nstr(sv[2],14):>18s}   1/ep {mp.nstr(sv[1]*dl,8):>12s}   1/ep^2 {mp.nstr(sv[0]*dl**2,4)}',flush=True)
    return solv[2],solv[1]*dl,solv[0]*dl**2
if __name__=='__main__':
    import sys
    Na,Nb=int(sys.argv[1]),int(sys.argv[2]); kmax=int(sys.argv[3]) if len(sys.argv)>3 else None; method=sys.argv[4] if len(sys.argv)>4 else 'ibp'
    f,p1,p2=static_sector(Na,Nb,kmax,verbose=True,method=method); print(f'G^{Na+Nb-1} m_a^{Na} m_b^{Nb}: finite {mp.nstr(f,20)}, simple pole {mp.nstr(p1,5)}, double pole {mp.nstr(p2,5)}')
