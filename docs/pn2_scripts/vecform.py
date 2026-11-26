# Reconstruct covariant vector/scalar forms from frame (n12=z) expressions.
import sympy as sp, pickle, itertools
from dalg import *
R=sp.Symbol('R',positive=True)
I3=range(3)
VEC={'n':(0,0,1),'v1':v1,'v2':v2,'a1':a1,'a2':a2,'b1':b1,'b2':b2}
def inv_list(names):
    L=[]
    for i,a in enumerate(names):
        for b in names[i:]:
            if a=='n' and b=='n': continue
            L.append((a,b))
    return L
def invval(p):
    a,b=p; return dot(VEC[a],VEC[b])
def invname(p):
    a,b=p
    if a=='n': return '(n%s)'%b
    return '(%s%s)'%(a,b) if a!=b else '%s^2'%a
def scalar_fit(ex,names=('n','v1','v2','a1','a2','b1','b2'),maxdeg=4):
    ex=sp.expand(ex)
    if ex==0: return 0
    invs=inv_list(list(names))
    syms=[sp.Symbol(invname(p)) for p in invs]
    # candidate monomials in invariants
    gens=[s for s in ex.free_symbols if s in set(sum([list(VEC[k]) for k in names if k!='n'],[]))]
    # weight: velocity components count 1, a count 2, b count 3
    w={}
    for k in names:
        if k=='n': continue
        for c in VEC[k]: w[c]={'v':1,'a':2,'b':3}[k[0]]
    P=sp.Poly(ex,*gens) if gens else None
    if P is None: return ex
    degs=set(sum(w[g]*e_ for g,e_ in zip(gens,m)) for m in P.monoms())
    wi=[ (0 if a=='n' else {'v':1,'a':2,'b':3}[a[0]])+(0 if b=='n' else {'v':1,'a':2,'b':3}[b[0]]) for a,b in invs]
    out=0
    for D in degs:
        part=sum(c*sp.prod([g**e_ for g,e_ in zip(gens,m)]) for m,c in P.terms() if sum(w[g]*e_ for g,e_ in zip(gens,m))==D)
        # monomials of invariants with total weight D
        mons=[]
        def rec(i,cur,wt):
            if wt==D: mons.append(cur); return
            if i==len(invs): return
            for k in range(0,(D-wt)//max(wi[i],1)+1 if wi[i]>0 else 1):
                if wt+k*wi[i]>D: break
                rec(i+1,cur+[(i,k)],wt+k*wi[i])
        rec(0,[],0)
        cs=sp.symbols('c0:%d'%len(mons))
        ans=sum(c*sp.prod([invval(invs[i])**k for i,k in mm]) for c,mm in zip(cs,mons))
        eqs=sp.Poly(sp.expand(ans-part),*gens).coeffs()
        sol=sp.solve(eqs,cs,dict=True)
        if not sol: raise ValueError('no fit')
        sol=sol[0]
        out+=sum(sol.get(c,0)*sp.prod([sp.Symbol(invname(invs[i]))**k for i,k in mm]) for c,mm in zip(cs,mons))
    return sp.expand(out)
def vector_fit(comps,names=('n','v1','v2','a1','a2','b1','b2')):
    """comps: 3 frame components. returns dict basis->scalar coefficient (in invariants)."""
    gens=sorted(set().union(*[sp.expand(c).free_symbols for c in comps]),key=str)
    # ansatz: sum_B C_B * B ; determine C_B by a brute-force linear fit over invariant monomials
    res={}
    cand=[k for k in names]
    # Build generic ansatz with unknown scalar polynomials: degree bookkeeping
    w={'n':0}
    for k in names:
        if k!='n': w[k]={'v':1,'a':2,'b':3}[k[0]]
    vg=[c for k in names if k!='n' for c in VEC[k]]
    allc=sp.Integer(0); unknowns=[]
    invs=inv_list(list(names)); wi=[w[a]+w[b] for a,b in invs]
    comps=[sp.expand(c) for c in comps]
    Ptot=[sp.Poly(c,*vg) if c!=0 else None for c in comps]
    degs=set()
    for P_ in Ptot:
        if P_ is None: continue
        for m in P_.monoms():
            degs.add(sum(({'v':1,'a':2,'b':3}[str(g)[0]])*e_ for g,e_ in zip(vg,m)))
    terms=[]
    for D in degs:
        for B in cand:
            Db=D-w[B]
            if Db<0: continue
            mons=[]
            def rec(i,cur,wt):
                if wt==Db: mons.append(cur); return
                if i==len(invs): return
                kmax=(Db-wt)//wi[i] if wi[i]>0 else 0
                for k in range(0,kmax+1): rec(i+1,cur+[(i,k)],wt+k*wi[i])
            rec(0,[],0)
            for mm in mons: terms.append((B,mm))
    cs=sp.symbols('k0:%d'%len(terms))
    eqs=[]
    for comp in I3:
        ans=sum(c*sp.prod([invval(invs[i])**k for i,k in mm])*VEC[B][comp] for c,(B,mm) in zip(cs,terms))
        eqs+=sp.Poly(sp.expand(ans-comps[comp]),*vg).coeffs()
    sol=sp.solve(eqs,cs,dict=True)[0]
    out={}
    for c,(B,mm) in zip(cs,terms):
        val=sol.get(c,c)
        if val==c: val=0     # free parameter -> 0 (basis degeneracy)
        if val!=0:
            out[B]=out.get(B,0)+val*sp.prod([sp.Symbol(invname(invs[i]))**k for i,k in mm])
    return {k:sp.factor(v) for k,v in out.items()}
