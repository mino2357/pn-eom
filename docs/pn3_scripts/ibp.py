"""Massless propagator-type integrals with any number of loops, at a numerical (rational) value of d:
     I(a) = int prod_i d^dl_i/pi^(d/2)  prod_j (q_j^2)^(-a_j),   q_j = c_j0 p + sum_i c_ji l_i,   p^2 = 1,
for a complete family of N = L(L+1)/2 + L forms q_j (every scalar product l_i.l_k, l_i.p is a linear combination of the q_j^2 and p^2).

 * Family.ibp(a, d): the L(L+1) integration-by-parts relations  0 = int d/dl_i . (v prod (q_j^2)^(-a_j)),  v in {l_1..l_L, p}, generated mechanically.
 * reduce(): Laporta's algorithm: the relations of all seeds in a range are solved by Gaussian elimination, always eliminating the most
   complicated integral (number of lines, sum of positive indices, sum of numerator powers).  Exact rational arithmetic.
 * sp_eval(): integrals without numerators in which the loop momenta can be integrated one after the other, each appearing in exactly two
   propagators (series-parallel graphs): nested one-loop integrals  int d^dl/pi^(d/2) (l^2)^-a ((l-Q)^2)^-b = G(a,b) (Q^2)^(d/2-a-b),
   with real indices.  It also decides whether a sector is scaleless (a loop momentum that appears in at most one propagator).
No graph and no topology-specific rule is used.  Independent of kite.py (which is used as a check at two loops)."""
from fractions import Fraction as Fr
import itertools, mpmath as mp
def _rank(rows):
    M=[list(map(Fr,r)) for r in rows]; rk=0; ncol=len(M[0]) if M else 0
    for c in range(ncol):
        piv=next((r for r in range(rk,len(M)) if M[r][c]!=0),None)
        if piv is None: continue
        M[rk],M[piv]=M[piv],M[rk]; pv=M[rk][c]; M[rk]=[x/pv for x in M[rk]]
        for r in range(len(M)):
            if r!=rk and M[r][c]!=0:
                f=M[r][c]; M[r]=[x-f*y for x,y in zip(M[r],M[rk])]
        rk+=1
        if rk==len(M): break
    return rk
def _inverse(A):
    n=len(A); M=[list(map(Fr,A[i]))+[Fr(int(i==j)) for j in range(n)] for i in range(n)]
    for c in range(n):
        piv=next(r for r in range(c,n) if M[r][c]!=0); M[c],M[piv]=M[piv],M[c]; pv=M[c][c]; M[c]=[x/pv for x in M[c]]
        for r in range(n):
            if r!=c and M[r][c]!=0:
                f=M[r][c]; M[r]=[x-f*y for x,y in zip(M[r],M[c])]
    return [row[n:] for row in M]
def _nullvec(rows,n):
    """a primitive integer vector annihilated by all rows (rows span a space of dimension n-1)"""
    M=[list(map(Fr,r)) for r in rows]; piv=[]; rk=0
    for c in range(n):
        p_=next((r for r in range(rk,len(M)) if M[r][c]!=0),None)
        if p_ is None: continue
        M[rk],M[p_]=M[p_],M[rk]; pv=M[rk][c]; M[rk]=[x/pv for x in M[rk]]
        for r in range(len(M)):
            if r!=rk and M[r][c]!=0:
                f=M[r][c]; M[r]=[x-f*y for x,y in zip(M[r],M[rk])]
        piv.append(c); rk+=1
    free=[c for c in range(n) if c not in piv]; assert len(free)==1
    v=[Fr(0)]*n; v[free[0]]=Fr(1)
    for r,c in enumerate(piv): v[c]=-M[r][free[0]]
    import math
    den=1
    for x in v: den=den*x.denominator//math.gcd(den,x.denominator)
    w=[int(x*den) for x in v]; g=0
    for x in w: g=math.gcd(g,abs(x))
    return [x//g for x in w]
# ---------------------------------------------------------------------- nested one-loop evaluation
def G1(a,b,d):
    """int d^dl/pi^(d/2) (l^2)^-a ((l-Q)^2)^-b = G1 (Q^2)^(d/2-a-b);  zero if a or b is a non-positive integer (scaleless)"""
    for x in (a,b):
        if abs(x-mp.nint(x))<mp.mpf(10)**(-mp.mp.dps//2) and x<0.5: return mp.mpf(0)
    return mp.gamma(d/2-a)*mp.gamma(d/2-b)*mp.gamma(a+b-d/2)/(mp.gamma(a)*mp.gamma(b)*mp.gamma(d-a-b))
class NotSeriesParallel(Exception): pass
def sp_eval(forms,d):
    """forms: list of (vector (c_0; c_1..c_L), index); d: mpf.  Value of the integral (p^2 = 1).
       One loop momentum at a time: a direction v of the lattice of loop momenta on which exactly two propagators depend is found, the coordinates
       are changed by a unimodular transformation that makes v a coordinate axis (Jacobian 1), that coordinate is integrated with
           int d^dt/pi^(d/2) ((A + a t)^2)^-x ((B + b t)^2)^-y = |a|^(-2x) |b|^(-2y) G(x,y) ((bA - aB)^2/(ab)^2)^(d/2-x-y)
       and dropped.  The result does not depend on the choice of loop momenta or on the order of the propagators (verify_ibp.py)."""
    L=len(forms[0][0])-1; val=mp.mpf(1); cur=[(list(v),mp.mpf(a)) for v,a in forms]; eps=mp.mpf(10)**(-mp.mp.dps//2)
    while True:
        merged={}
        for v,a in cur:                                        # equal momenta up to sign: the indices add
            lead=next((x for x in v if x!=0),None); assert lead is not None, 'zero momentum'
            key=tuple(x if lead>0 else -x for x in v); merged[key]=merged.get(key,mp.mpf(0))+a
        cur=[(list(v),a) for v,a in merged.items() if abs(a)>eps]
        if L==0:
            for v,a in cur: val*=mp.mpf(v[0]**2)**(-a)          # only powers of p^2 are left
            return val
        rows=[v[1:] for v,_ in cur]; n=len(cur)
        if not rows or _rank(rows)<L: return mp.mpf(0)          # a loop momentum on which nothing depends: scaleless
        for j in range(n):                                      # a loop direction on which a single propagator depends: scaleless
            oth=[rows[k] for k in range(n) if k!=j]
            if (not oth) or _rank(oth)<L: return mp.mpf(0)
        done=False
        for i,j in itertools.combinations(range(n),2):
            oth=[rows[k] for k in range(n) if k not in (i,j)]
            if (_rank(oth) if oth else 0)!=L-1: continue
            v=_nullvec(oth,L) if oth else [1]                   # primitive lattice vector on which only the propagators i and j depend
            while sum(1 for x in v if x)>1:                     # unimodular change of coordinates: x' = E x reduces v to a unit vector,
                nz=sorted((k for k in range(L) if v[k]),key=lambda k: abs(v[k])); b,a_=nz[0],nz[-1]; q=v[a_]//v[b]
                v[a_]-=q*v[b]                                   # the functionals transform with the inverse: c_b += q c_a
                for f,_ in cur: f[1+b]+=q*f[1+a_]
            k=next(k for k in range(L) if v[k]); assert abs(v[k])==1
            ai=cur[i][0][1+k]*v[k]; aj=cur[j][0][1+k]*v[k]; assert ai!=0 and aj!=0 and all(cur[m][0][1+k]==0 for m in range(n) if m not in (i,j))
            x,y=cur[i][1],cur[j][1]; g=G1(x,y,d)
            if g==0: return mp.mpf(0)
            Q=[aj*p_-ai*q_ for p_,q_ in zip(cur[i][0],cur[j][0])]; assert Q[1+k]==0
            if not any(Q): return mp.mpf(0)                     # the two propagators coincide: scaleless
            val*=g*mp.mpf(abs(ai))**(-2*x)*mp.mpf(abs(aj))**(-2*y)*mp.mpf(abs(ai*aj))**(-2*(d/2-x-y))
            cur=[cur[m] for m in range(n) if m not in (i,j)]+[(Q,x+y-d/2)]
            cur=[(f[:1+k]+f[2+k:],a) for f,a in cur]; L-=1; done=True; break
        if not done: raise NotSeriesParallel(str(cur))
# ---------------------------------------------------------------------- families and integration by parts
class Family:
    def __init__(s,forms,L):
        s.forms=[tuple(f) for f in forms]; s.L=L; s.N=L*(L+1)//2+L; assert len(forms)==s.N, 'the family must have %d forms'%s.N
        s.inv=[(u,v) for u in range(L+1) for v in range(u,L+1) if (u,v)!=(0,0)]
        M=[[c[u]*c[v]*(1 if u==v else 2) for (u,v) in s.inv] for c in s.forms]; assert _rank(M)==s.N, 'the forms are not independent'
        s.Minv=_inverse(M); s.const=[c[0]**2 for c in s.forms]; s.cache={}
    def dot(s,x,y):
        """x.y for vectors over (p, l_1..l_L) as (coefficients of the q_j^2, constant)"""
        w=[Fr(0)]*s.N; w0=Fr(x[0]*y[0])
        for k,(u,v) in enumerate(s.inv):
            c=x[u]*y[v]+(x[v]*y[u] if u!=v else 0)
            if c==0: continue
            for j in range(s.N):                               # invariant_k = sum_j Minv[k][j] (q_j^2 - const_j)
                m=s.Minv[k][j]
                if m!=0: w[j]+=c*m; w0-=c*m*s.const[j]
        return w,w0
    def ibp(s,a,d):
        L=s.L; N=s.N; out=[]
        for i in range(1,L+1):
            for vi in list(range(1,L+1))+[0]:
                v=tuple(int(k==vi) for k in range(L+1)); rel={}
                if vi==i: rel[a]=Fr(d)
                for j in range(N):
                    if a[j]==0 or s.forms[j][i]==0: continue
                    key=(j,vi)
                    if key not in s.cache: s.cache[key]=s.dot(s.forms[j],v)
                    w,w0=s.cache[key]; c=-2*a[j]*s.forms[j][i]; up=a[:j]+(a[j]+1,)+a[j+1:]
                    if w0!=0: rel[up]=rel.get(up,0)+c*w0
                    for m in range(N):
                        if w[m]!=0:
                            b=up[:m]+(up[m]-1,)+up[m+1:]; rel[b]=rel.get(b,0)+c*w[m]
                rel={k:x for k,x in rel.items() if x!=0}
                if rel: out.append(rel)
        return out
def ckey(a): return (sum(1 for x in a if x>0),sum(x for x in a if x>0),-sum(x for x in a if x<0),a)
def reduce(fam,targets,d,lines,dps=120,extra_dots=1,extra_num=0,verbose=False):
    """values of the target integrals at the rational dimension d: {index tuple: mpf}"""
    mp.mp.dps=dps; dm=mp.mpf(d.numerator)/mp.mpf(d.denominator); N=fam.N; zc={}
    def zero(a):
        S=tuple(j for j in range(N) if a[j]>0)
        if S not in zc:
            if any(j not in lines for j in S): zc[S]=True
            else:
                try: zc[S]=(sp_eval([(fam.forms[j],1) for j in S],dm)==0) if S else True
                except NotSeriesParallel: zc[S]=False
        return zc[S]
    targets=[t for t in targets if not zero(t)]
    if not targets: return {}
    rd=max(sum(x-1 for x in t if x>0) for t in targets)+extra_dots; sm=max(-sum(x for x in t if x<0) for t in targets)+extra_num
    sectors=set()
    for t in targets:
        S=[j for j in range(N) if t[j]>0]
        for k in range(1,len(S)+1):
            for sub in itertools.combinations(S,k):
                if not zero(tuple(int(j in sub) for j in range(N))): sectors.add(sub)
    seeds=[]
    for S in sectors:
        rest=[j for j in range(N) if j not in S]
        for dots in range(rd+1):
            for dpat in itertools.combinations_with_replacement(S,dots):
                for s_ in range(sm+1):
                    for npat in itertools.combinations_with_replacement(rest,s_):
                        a=[0]*N
                        for j in S: a[j]=1
                        for j in dpat: a[j]+=1
                        for j in npat: a[j]-=1
                        seeds.append(tuple(a))
    seeds.sort(key=ckey); sol={}
    def expand(rel):
        out={}
        stack=list(rel.items())
        while stack:
            k,x=stack.pop()
            if zero(k): continue
            if k in sol:
                for k2,x2 in sol[k].items(): stack.append((k2,x*x2))
            else: out[k]=out.get(k,0)+x
        return {k:x for k,x in out.items() if x!=0}
    neq=0
    for a in seeds:
        for rel in fam.ibp(a,d):
            rel=expand(rel); neq+=1
            if not rel: continue
            piv=max(rel,key=ckey); c=rel.pop(piv); sol[piv]={k:-x/c for k,x in rel.items()}
    res={}; mval={}
    for t in targets:
        ex=expand({t:Fr(1)}); tot=mp.mpf(0)
        for k,x in ex.items():
            if k not in mval:
                assert all(y>=0 for y in k), ('unreduced integral with numerators: enlarge the range of seeds',k)
                mval[k]=sp_eval([(fam.forms[j],k[j]) for j in range(N) if k[j]>0],dm)
            tot+=mp.mpf(x.numerator)/mp.mpf(x.denominator)*mval[k]
        res[t]=tot
    if verbose: print(f'   IBP: {len(seeds)} seeds, {neq} relations, {len(sectors)} sectors, {len(mval)} master integrals: {sorted(mval)}')
    return res
