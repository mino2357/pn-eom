# Rotation-invariant form of the PN-expanded action density (output of action_pn3.py).
# Factors: V (weight 2), V_i (3), R_i (5), W_ij (4); derivative d_t (weight 1) or d_k (weight 0); calL is quadratic in first derivatives.
# All complete contractions are generated, deduplicated, and calL_n is written as a linear combination (exact check).
import sympy as sp, pickle, itertools, sys, numpy as np
from fractions import Fraction
e=sp.symbols('epsilon')
FIELDS={'V':(2,0),'Vi':(3,1),'Ri':(5,1),'W':(4,2)}
X='xyz'
def jet(field,idx,der):
    """sympy symbol used by action_pn3.py"""
    if field=='V': n='V'
    elif field=='Vi': n='V'+X[idx[0]]
    elif field=='Ri': n='R'+X[idx[0]]
    else: n='W'+''.join(sorted(X[idx[0]]+X[idx[1]]))
    return sp.Symbol(n+('_'+der if der else ''))
def matchings(slots):
    if not slots: yield []; return
    a=slots[0]
    for i in range(1,len(slots)):
        for rest in matchings(slots[1:i]+slots[i+1:]): yield [(a,slots[i])]+rest
def build(factors):
    """factors: list of (field, der) with der in ('', 't', 'k'). returns list of (label, expr) for all distinct contractions"""
    slots=[]; 
    for f,(fld,der) in enumerate(factors):
        for s in range(FIELDS[fld][1]): slots.append((f,'f%d'%s))
        if der=='k': slots.append((f,'d'))
    if len(slots)%2: return []
    out={}
    for mt in matchings(slots):
        npair=len(mt); expr=0
        for vals in itertools.product(range(3),repeat=npair):
            val={}
            for (a,b),v in zip(mt,vals): val[a]=v; val[b]=v
            term=1
            for f,(fld,der) in enumerate(factors):
                idx=[val[(f,'f%d'%s)] for s in range(FIELDS[fld][1])]
                d='t' if der=='t' else (X[val[(f,'d')]] if der=='k' else '')
                term*=jet(fld,idx,d)
            expr+=term
        expr=sp.expand(expr)
        if expr==0: continue
        key=sp.srepr(expr)
        if key not in out:
            out[key]=(label(factors,mt),expr)
    return list(out.values())
def label(factors,mt):
    names='ijklmnpq'; val={}
    for (a,b),nm in zip(mt,names): val[a]=nm; val[b]=nm
    parts=[]
    for f,(fld,der) in enumerate(factors):
        idx=''.join(val[(f,'f%d'%s)] for s in range(FIELDS[fld][1]))
        base={'V':'V','Vi':'V','Ri':'R','W':'W'}[fld]+('_'+idx if idx else '')
        d='d_t ' if der=='t' else ('d_%s '%val[(f,'d')] if der=='k' else '')
        parts.append(d+base)
    return ' * '.join(parts)
def monomials(weight):
    """all factor lists with exactly two differentiated factors and given total weight"""
    dfac=[(f,d) for f in FIELDS for d in ('t','k')]
    res=[]
    for i,a in enumerate(dfac):
        for b in dfac[i:]:
            w=FIELDS[a[0]][0]+FIELDS[b[0]][0]+(a[1]=='t')+(b[1]=='t')
            rem=weight-w
            if rem<0: continue
            fl=list(FIELDS)
            def rec(k,rem,cur):
                if rem==0: res.append([a,b]+[(f,'') for f in cur]); return
                if k==len(fl): return
                wk=FIELDS[fl[k]][0]
                for p in range(rem//wk+1): rec(k+1,rem-p*wk,cur+[fl[k]]*p)
            rec(0,rem,[])
    return res
def decompose(Ln,weight):
    inv=[]
    for fac in monomials(weight): inv+=build(fac)
    # linear algebra over jet monomials
    polys=[sp.Poly(ex) for _,ex in inv]; target=sp.Poly(sp.expand(Ln))
    mons={}
    def vec(p):
        d={}
        gens=p.gens
        for m,c in p.terms():
            key=tuple(sorted((str(g),k) for g,k in zip(gens,m) if k))
            d[key]=d.get(key,0)+c
        return d
    vs=[vec(p) for p in polys]; vt=vec(target)
    for d in vs+[vt]:
        for k in d: mons.setdefault(k,len(mons))
    A=np.zeros((len(mons),len(inv))); b=np.zeros(len(mons))
    for j,d in enumerate(vs):
        for k,c in d.items(): A[mons[k],j]=float(c)
    for k,c in vt.items(): b[mons[k]]=float(c)
    c,res,rk,sv=np.linalg.lstsq(A,b,rcond=None)
    # prefer a sparse solution: greedily drop invariants not needed
    keep=list(range(len(inv)))
    cr=[Fraction(x).limit_denominator(1000) for x in c]
    chk=sp.expand(sum(sp.Rational(f.numerator,f.denominator)*inv[j][1] for j,f in enumerate(cr))-Ln)
    return inv,cr,rk,chk
if __name__=='__main__':
    d=pickle.load(open(sys.argv[1],'rb')); L=d['L']
    out={}
    for n in (4,6,8,10):
        inv,cr,rk,chk=decompose(L.coeff(e,n),n)
        print(f'--- calL_{n}: {len(inv)} invariants, rank {rk}, exact check: {chk==0}')
        terms=[(f,lab) for f,(lab,_) in zip(cr,inv) if f!=0]
        for f,lab in terms: print(f'   {str(f):>8s}  {lab}')
        out[n]=terms
    pickle.dump(out,open(sys.argv[2],'wb'))
