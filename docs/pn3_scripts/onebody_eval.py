"""Lagrangian of a test particle b in the metric of body a (onebody.py):  all sectors  G^n m_a^n m_b  of the Fokker Lagrangian.
L_b = -m_b c^2 sqrt(-g_{mu nu}(y_b) v_b^mu v_b^nu / c^2),  g_{mu nu} = (-det gothic^{..})^(1/(d-1)) gothic_{mu nu}.
The computation is repeated with K = 0, 1, 2, ... explicit extra dimensions and continued to K = d - 3 = ep.
Output (pickle): {(n, order): {'finite': str, 'pole': str, 'pole2': str}} with  L = finite + pole*(1/ep - n ln(D qbar^(1/2)/l0)) + ...,
coefficient of (G_N m_a)^n m_b at c^-order; symbols as in g2.py (a: jets of the heavy body, b: of the test body, d = y_a - y_b).
Usage: python3 onebody_eval.py NG WMAX out.pkl [Kmax]"""
import sympy as sp, sys, time, pickle
from sympy.polys.rings import ring
from sympy import QQ
import onebody as ob
names=ob._names+['b1_0','b1_1','b1_2','d0','d1','d2','Di']
_r=ring(names,QQ); R2=_r[0]; G2=_r[1:]
VA=[list(G2[3*n:3*n+3]) for n in range(ob.NLEV)]; VB=list(G2[3*ob.NLEV:3*ob.NLEV+3]); DV=list(G2[3*ob.NLEV+3:3*ob.NLEV+6]); DI=G2[-1]
D2=sum(x*x for x in DV)
LO,HI=ob.LO,ob.HI
def l_add(a,b,f=1):
    out=dict(a)
    for n,c in b.items():
        v=out.get(n,0)+c*f
        if v==0: out.pop(n,None)
        else: out[n]=v
    return out
def l_mul(a,b):
    out={}
    for n1,c1 in a.items():
        for n2,c2 in b.items():
            n=n1+n2
            if LO<=n<=HI:
                v=out.get(n,0)+c1*c2
                if v==0: out.pop(n,None)
                else: out[n]=v
    return out
class GS:
    """graded scalars: dict (n,w) -> Laurent"""
    def __init__(s,NG,WMAX): s.NG=NG; s.WMAX=WMAX
    def add(s,A,B,f=1):
        out=dict(A)
        for k,c in B.items():
            v=l_add(out.get(k,{}),c,f)
            if v: out[k]=v
            else: out.pop(k,None)
        return out
    def mul(s,A,B):
        out={}
        for (n1,w1),a in A.items():
            for (n2,w2),b in B.items():
                if n1+n2>s.NG or w1+w2>s.WMAX: continue
                p=l_mul(a,b)
                if not p: continue
                k=(n1+n2,w1+w2); v=l_add(out.get(k,{}),p)
                if v: out[k]=v
                else: out.pop(k,None)
        return out
    def scal(s,A,c): return {k:{n:v*c for n,v in L.items()} for k,L in A.items()} if c!=0 else {}
    def const(s,c): return {(0,0):{0:R2(c)}}
def evaluate(scf,K):
    """single-centre function at x = y_b:  rho = -d (physical components), rho_perp = 0, r^(g + e ep) -> D^g (D^(e ep) factored out)"""
    out={}
    conv=R2.ring_new if hasattr(R2,'ring_new') else R2
    for (g,e,M),L in scf.items():
        if any(M[3:]): continue
        mon=R2.one
        for i in range(3): mon=mon*(-DV[i])**M[i]
        mon=mon*(DI**(-g) if g<=0 else D2**((g+1)//2)*DI**(g%2))
        for n,c in L.items():
            cc=R2(c.as_expr()) if not c.is_ground else R2(c.LC if c!=0 else 0)
            v=out.get(n,0)+cc*mon
            if v==0: out.pop(n,None)
            else: out[n]=v
    return out
def lagrangian(K,NG,WMAX,log=print):
    cx=ob.Ctx(K,NG,WMAX); H=ob.solve(cx,log); gs=GS(NG,WMAX); Dm=cx.D; R=range(Dm)
    h=[[{k:evaluate(v,K) for k,v in H[a][b].items()} for b in R] for a in R]; h=[[{k:v for k,v in h[a][b].items() if v} for b in R] for a in R]
    eta=ob.ETA
    X=[[gs.scal(h[a][b],eta(a)) for b in R] for a in R]                       # X^a_b = eta_{aa} h^{ab}
    # tr ln(1+X) and (-det)^(c_d)
    P=[[X[a][b] for b in R] for a in R]; TL={}
    for j in range(1,NG+1):
        tr={}
        for a in R: tr=gs.add(tr,P[a][a])
        TL=gs.add(TL,tr,sp.Rational((-1)**(j+1),j))
        if j<NG: P=[[_sum(gs,[gs.mul(P[a][c],X[c][b]) for c in R]) for b in R] for a in R]
    CDl={n:R2(c.LC) for n,c in ob.CD.items()}
    arg={k:l_mul(L,CDl) for k,L in TL.items()}; sq=gs.const(1); term=gs.const(1)
    for j in range(1,NG+1):
        term=gs.scal(gs.mul(term,arg),sp.Rational(1,j)); sq=gs.add(sq,term)
    # N_{ab} = eta - h_{ab} + ...
    Xl=[[gs.scal(h[a][b],-eta(a)*eta(b)) for b in R] for a in R]
    N=[[gs.const(eta(a)) if a==b else {} for b in R] for a in R]; term=[[dict(Xl[a][b]) for b in R] for a in R]
    for it in range(NG):
        N=[[gs.add(N[a][b],term[a][b]) for b in R] for a in R]
        if it<NG-1: term=[[_sum(gs,[gs.scal(gs.mul(term[a][c],Xl[c][b]),eta(c)) for c in R]) for b in R] for a in R]
    g=[[gs.mul(sq,N[a][b]) for b in range(4)] for a in range(4)]
    # Q = -(g00 + 2 eps g0i v^i + eps^2 gij v^i v^j)
    def shift(A,dw,c): return {(n,w+dw):{m:v*c for m,v in L.items()} for (n,w),L in A.items() if w+dw<=WMAX}
    Q=gs.scal(g[0][0],-1)
    for i in range(3):
        Q=gs.add(Q,shift(g[0][i+1],1,VB[i]),-2)
        for j in range(3): Q=gs.add(Q,shift(g[i+1][j+1],2,VB[i]*VB[j]),-1)
    Y=gs.add(Q,gs.const(1),-1); S={}; p=gs.const(1)
    for j in range(0,WMAX//2+1):
        S=gs.add(S,p,sp.binomial(sp.Rational(1,2),j)); p=gs.mul(p,Y)
    return {(n,w-2):{m:-v for m,v in L.items()} for (n,w),L in S.items() if n>=1}          # L_b/m_b:  -sqrt(Q)/eps^2
def _sum(gs,lst):
    out={}
    for x in lst:
        if x: out=gs.add(out,x)
    return out
def continue_in_K(res):
    """res: list over K=0..Kmax of {(n,order): Laurent}; polynomial interpolation in K, then K -> ep"""
    Kmax=len(res)-1; keys=set().union(*[set(r) for r in res]); out={}; top={}
    x=sp.Symbol('x')
    for key in keys:
        pows=set().union(*[set(r.get(key,{})) for r in res]); L={}
        for m in pows:
            vals=[r.get(key,{}).get(m,R2.zero) for r in res]
            # Newton forward differences: f(K) = sum_j binom(K,j) Delta^j f(0);  binom(ep,j) is a polynomial in ep
            diffs=[]; cur=list(vals)
            for j in range(Kmax+1):
                diffs.append(cur[0]); cur=[cur[i+1]-cur[i] for i in range(len(cur)-1)]
            if m<=0: top[key]=top.get(key,0)+(1 if diffs[-1]!=0 else 0)
            for j,dj in enumerate(diffs):
                if dj==0: continue
                poly=sp.Poly(sp.expand(sp.binomial(x,j).expand(func=True)),x) if j else sp.Poly(1,x)
                for (pw,),cf in poly.terms():
                    if LO<=m+pw<=HI:
                        v=L.get(m+pw,0)+dj*QQ(cf.p,cf.q)
                        if v==0: L.pop(m+pw,None)
                        else: L[m+pw]=v
        out[key]=L
    return out,top
if __name__=='__main__':
    NG=int(sys.argv[1]); WMAX=int(sys.argv[2]); Kmax=int(sys.argv[4]) if len(sys.argv)>4 else 2
    res=[]; t0=time.time(); import os
    cdir=sys.argv[5] if len(sys.argv)>5 else None                     # optional cache directory (one file per K)
    for K in range(Kmax+1):
        fn=os.path.join(cdir,'ob_NG%d_W%d_K%d.pkl'%(NG,WMAX,K)) if cdir else None
        if fn and os.path.exists(fn):
            raw=pickle.load(open(fn,'rb')); r={key:{m:R2.from_dict({mon:QQ(*c) for mon,c in d.items()}) for m,d in L.items()} for key,L in raw.items()}
        else:
            r=lagrangian(K,NG,WMAX)
            if fn: pickle.dump({key:{m:{mon:(int(c.numerator),int(c.denominator)) for mon,c in p.to_dict().items()} for m,p in L.items()} for key,L in r.items()},open(fn,'wb'))
        res.append(r); print('K=%d done %.0fs'%(K,time.time()-t0),flush=True)
    out,top=continue_in_K(res)
    print('sectors whose highest finite difference in K is nonzero at powers ep^m, m <= 0 (should be empty):',{k:v for k,v in top.items() if v})
    D=sp.Symbol('D',positive=True); dump={}
    for key in sorted(out):
        L=out[key]; conv=lambda p: str(sp.expand(p.as_expr().subs(sp.Symbol('Di'),1/D))) if p!=0 else '0'
        dump[key]={'finite':conv(L.get(0,R2.zero)),'pole':conv(L.get(-1,R2.zero)),'pole2':conv(L.get(-2,R2.zero)),'pole3':conv(L.get(-3,R2.zero))}
        print(key,'terms: finite %d, 1/ep %d, 1/ep^2 %d'%(len(L.get(0,R2.zero).terms()) if L.get(0,0)!=0 else 0,len(L[-1].terms()) if -1 in L else 0,len(L[-2].terms()) if -2 in L else 0))
    pickle.dump(dump,open(sys.argv[3],'wb'))
