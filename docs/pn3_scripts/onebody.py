"""Metric of a single point mass on an arbitrary world-line, harmonic gauge, d = 3 + ep dimensions, by iteration in G with
PN-expanded time-symmetric propagators; all fields are sums of  rho^M r^(g + e*ep)  (rho = x - y_a) with coefficients that are
polynomials in the velocity, acceleration, ... of the particle (docs/fokker_3pn.md section 9).

Units: G m_a ktilde = 1 (the n-th order field carries (G m_a ktilde)^n and r^(-n ep)).   eps = 1/c is tracked by integer weights.
Extra dimensions: K explicit extra Cartesian components (all external vectors vanish there); results are polynomials in K and
are continued to K = d - 3 = ep by the caller.
"""
import sympy as sp, itertools, functools, sys, time, pickle
from sympy.polys.rings import ring
from sympy import QQ
NLEV=6
_names=['a%d_%d'%(n,i) for n in range(1,NLEV+1) for i in range(3)]
_r=ring(_names,QQ); Rg=_r[0]; _g=_r[1:]
VJ=[list(_g[3*n:3*n+3]) for n in range(NLEV)]          # VJ[0] = velocity, VJ[1] = acceleration, ...
ONE=Rg.one; ZERO=Rg.zero
STATIC=[False]
def set_static():
    """body at rest: all velocity, acceleration, ... variables are set to zero (only static fields are generated)"""
    STATIC[0]=True
    for n in range(NLEV):
        for i in range(3): VJ[n][i]=ZERO
def Dt_poly(p):
    if p==0 or STATIC[0]: return ZERO
    assert all(p.diff(x)==0 for x in VJ[NLEV-1]), 'raise NLEV'
    out=ZERO
    for n in range(NLEV-1):
        for i in range(3):
            dp=p.diff(VJ[n][i])
            if dp!=0: out+=dp*VJ[n+1][i]
    return out
# ------------------------------------------------------------------ Laurent series in ep: dict power -> ring element
LO,HI=-3,2
def l_add(a,b,f=1):
    out=dict(a)
    for n,c in b.items():
        v=out.get(n,ZERO)+c*f
        if v==0: out.pop(n,None)
        else: out[n]=v
    return out
def l_mul(a,b):
    out={}
    for n1,c1 in a.items():
        for n2,c2 in b.items():
            n=n1+n2
            if LO<=n<=HI:
                v=out.get(n,ZERO)+c1*c2
                if v==0: out.pop(n,None)
                else: out[n]=v
    return out
def l_scal(a,c):
    if c==0: return {}
    return {n:v*c for n,v in a.items()}
def l_lin(c0,c1): return {n:Rg(v) for n,v in ((0,c0),(1,c1)) if v!=0}
def l_invlin(a,b):
    """1/(a + b ep)"""
    a=sp.Rational(a); b=sp.Rational(b)
    if a==0: return {-1:Rg(1/b)}
    return {n:Rg((-b/a)**n/a) for n in range(0,HI-LO+1) if n<=HI}
L1={0:ONE}
CD=l_invlin(2,1)                       # c_d = 1/(d-1) = 1/(2+ep)
# ------------------------------------------------------------------ single-centre functions: dict (g,e,M) -> Laurent
def s_add(A,B,f=1):
    out=dict(A)
    for k,c in B.items():
        v=l_add(out.get(k,{}),c,f)
        if v: out[k]=v
        else: out.pop(k,None)
    return out
def s_mul(A,B):
    out={}
    for (g1,e1,M1),c1 in A.items():
        for (g2,e2,M2),c2 in B.items():
            c=l_mul(c1,c2)
            if not c: continue
            k=(g1+g2,e1+e2,tuple(x+y for x,y in zip(M1,M2)))
            v=l_add(out.get(k,{}),c)
            if v: out[k]=v
            else: out.pop(k,None)
    return out
def s_scal(A,L):
    out={}
    for k,c in A.items():
        v=l_mul(c,L)
        if v: out[k]=v
    return out
def s_dx(A,i):
    """d/dx^i"""
    out={}
    def add(k,c):
        v=l_add(out.get(k,{}),c)
        if v: out[k]=v
        else: out.pop(k,None)
    for (g,e,M),c in A.items():
        if M[i]>0:
            M2=list(M); M2[i]-=1; add((g,e,tuple(M2)),l_scal(c,M[i]))
        M2=list(M); M2[i]+=1; add((g-2,e,tuple(M2)),l_mul(c,l_lin(g,e)))
    return out
def s_dt(A):
    """d/dt at fixed x"""
    out={}
    for k,c in A.items():
        dc={n:Dt_poly(v) for n,v in c.items()}; dc={n:v for n,v in dc.items() if v!=0}
        if dc: out[k]=dc
    for i in range(3):
        out=s_add(out,s_scal(s_dx(A,i),{0:-VJ[0][i]}))
    return out
@functools.lru_cache(None)
def _invlap_mono(g,e,M):
    """Delta^-1 ( rho^M r^(g+e ep) ) in d = 3+ep:  Delta(rho^M r^lam) = lam(lam+d-2+2|M|) rho^M r^(lam-2) + sum M_i(M_i-1) rho^(M-2e_i) r^lam"""
    nM=sum(M); res={(g+2,e,M):L1}
    for i in range(len(M)):
        if M[i]>=2:
            M2=list(M); M2[i]-=2
            res=s_add(res,_invlap_mono(g+2,e,tuple(M2)),-M[i]*(M[i]-1))
    den=l_mul(l_invlin(g+2,e),l_invlin(g+3+2*nM,e+1))
    return s_scal(res,den)
def s_invlap(A):
    out={}
    for (g,e,M),c in A.items():
        out=s_add(out,s_scal(_invlap_mono(g,e,M),c))
    return out
# ------------------------------------------------------------------ graded fields: dict (n, w) -> SCF   (n: order in G, w: power of 1/c)
class Ctx:
    def __init__(s,K,NG,WMAX): s.K=K; s.n=3+K; s.D=4+K; s.NG=NG; s.WMAX=WMAX; s.Z=tuple([0]*(3+K))
def g_add(A,B,f=1):
    out=dict(A)
    for k,c in B.items():
        v=s_add(out.get(k,{}),c,f)
        if v: out[k]=v
        else: out.pop(k,None)
    return out
def g_mul(cx,A,B):
    out={}
    for (n1,w1),a in A.items():
        for (n2,w2),b in B.items():
            if n1+n2>cx.NG or w1+w2>cx.WMAX: continue
            p=s_mul(a,b)
            if not p: continue
            k=(n1+n2,w1+w2); v=s_add(out.get(k,{}),p)
            if v: out[k]=v
            else: out.pop(k,None)
    return out
def g_scal(A,L): 
    out={}
    for k,a in A.items():
        v=s_scal(a,L)
        if v: out[k]=v
    return out
def g_d(cx,A,mu):
    out={}
    for (n,w),a in A.items():
        if mu==0:
            if w+1>cx.WMAX: continue
            v=s_dt(a); k=(n,w+1)
        else:
            v=s_dx(a,mu-1); k=(n,w)
        if v: out[k]=v
    return out
def const(cx,c=1): return {(0,0):{(0,0,cx.Z):{0:Rg(c)}}}
ETA=lambda mu: -1 if mu==0 else 1
def wt(mu,nu): return 2 if (mu,nu)==(0,0) else (3 if min(mu,nu)==0 else 4)
# ------------------------------------------------------------------ linear field
def gamma_series(nmax):
    """coefficients of eps^(2j) of (1 - eps^2 v^2)^(-1/2)"""
    v2=sum(x*x for x in VJ[0]); out=[]; p=ONE
    for j in range(nmax+1):
        out.append(p*Rg(sp.binomial(2*j,j)/4**j)); p=p*v2
    return out
def linear_field(cx):
    """h_1^{mu nu} = -4 sum_k eps^(2k) c_k d_t^(2k)[gamma v^mu v^nu r^(2k-1-ep)],  c_k = prod 1/(2j(2j-1-ep))"""
    H=[[{} for _ in range(cx.D)] for _ in range(cx.D)]
    gam=gamma_series(cx.WMAX//2)
    for mu in range(4):
        for nu in range(mu,4):
            w0=wt(mu,nu); pref=(ONE if mu==0 else VJ[0][mu-1])*(ONE if nu==0 else VJ[0][nu-1]); F={}
            for k in range((cx.WMAX-w0)//2+1):
                ck=L1
                for j in range(1,k+1): ck=l_mul(ck,l_scal(l_invlin(2*j-1,-1),sp.Rational(1,2*j)))
                for jg in range((cx.WMAX-w0-2*k)//2+1):
                    coef=gam[jg]*pref*(-4)
                    if coef==0: continue
                    S={(2*k-1,-1,cx.Z):{0:coef}}
                    for _ in range(2*k): S=s_dt(S)
                    S=s_scal(S,ck); key=(1,w0+2*k+2*jg)
                    F[key]=s_add(F.get(key,{}),S)
            H[mu][nu]=F; H[nu][mu]=F
    return H
# ------------------------------------------------------------------ nonlinear source and iteration
def lowered_inverse(cx,H):
    """N_{ab} = (eta + h)^{-1}_{ab} = eta - h + hh - ...  (graded, truncated)"""
    X=[[g_scal(H[a][b],{0:Rg(-ETA(a)*ETA(b))}) for b in range(cx.D)] for a in range(cx.D)]       # -h_{ab}
    N=[[ (const(cx,ETA(a)) if a==b else {}) for b in range(cx.D)] for a in range(cx.D)]
    term=[[dict(X[a][b]) for b in range(cx.D)] for a in range(cx.D)]
    for it in range(cx.NG):
        N=[[g_add(N[a][b],term[a][b]) for b in range(cx.D)] for a in range(cx.D)]
        if it==cx.NG-1: break
        new=[[{} for _ in range(cx.D)] for _ in range(cx.D)]          # term_{ab} -> term_{ac} eta^{cc} X_{cb}
        for a in range(cx.D):
            for c in range(cx.D):
                if not term[a][c]: continue
                for b in range(cx.D):
                    if X[c][b]: new[a][b]=g_add(new[a][b],g_mul(cx,term[a][c],X[c][b]),ETA(c))
        term=new
    return N
def el_expression(cx,H):
    """E_{kl} = delta(int calL)/delta h^{kl}  (exact formula, docs eq. (9.4)), graded"""
    D=cx.D; R=range(D)
    N=lowered_inverse(cx,H)
    dH=[[[g_d(cx,H[a][b],m) for b in R] for a in R] for m in R]                       # dH[m][a][b] = d_m h^{ab}
    A=[[[{} for _ in R] for _ in R] for _ in R]                                         # A[r][k][b] = N_{ka} d_r h^{ab}
    for r in R:
        for k in R:
            for b in R:
                acc={}
                for a in R:
                    if N[k][a] and dH[r][a][b]: acc=g_add(acc,g_mul(cx,N[k][a],dH[r][a][b]))
                A[r][k][b]=acc
    B=[[[{} for _ in R] for _ in R] for _ in R]                                         # B[r][k][l] = A[r][k][b] N_{bl}
    for r in R:
        for k in R:
            for l in R:
                acc={}
                for b in R:
                    if A[r][k][b] and N[b][l]: acc=g_add(acc,g_mul(cx,A[r][k][b],N[b][l]))
                B[r][k][l]=acc
    t=[{} for _ in R]
    for r in R:
        for k in R: t[r]=g_add(t[r],A[r][k][k])
    Z=[[[g_add(B[s][a][b],g_scal(g_mul(cx,N[a][b],t[s]),CD),-1) if (N[a][b] and t[s]) else B[s][a][b] for b in R] for a in R] for s in R]
    Gu=[[g_add(const(cx,ETA(a)) if a==b else {},H[a][b]) for b in R] for a in R]
    E=[[{} for _ in R] for _ in R]
    for k in R:
        for l in R:
            acc={}
            for a in R:                                                               # -1/2 Z_{l,ab} d_k h^{ab}
                for b in R:
                    if Z[l][a][b] and dH[k][a][b]: acc=g_add(acc,g_mul(cx,Z[l][a][b],dH[k][a][b]),sp.Rational(-1,2))
            for r in R:                                                               # d_r( g^{rs} Z_{s,kl} )
                inner={}
                for s in R:
                    if Gu[r][s] and Z[s][k][l]: inner=g_add(inner,g_mul(cx,Gu[r][s],Z[s][k][l]))
                if inner: acc=g_add(acc,g_d(cx,inner,r))
            for r in R:                                                               # g^{rs}[A_{r,k}^b B_{s,lb} - c B_{r,kl} t_s]
                for s in R:
                    if not Gu[r][s]: continue
                    inner={}
                    for b in R:
                        if A[r][k][b] and B[s][l][b]: inner=g_add(inner,g_mul(cx,A[r][k][b],B[s][l][b]))
                    if B[r][k][l] and t[s]: inner=g_add(inner,g_scal(g_mul(cx,B[r][k][l],t[s]),CD),-1)
                    if inner: acc=g_add(acc,g_mul(cx,Gu[r][s],inner))
            for m in R:                                                               # -(A_{m,k}^n A_{n,l}^m - A_{m,k}^m A_{n,l}^n)
                for n in R:
                    if A[m][k][n] and A[n][l][m]: acc=g_add(acc,g_mul(cx,A[m][k][n],A[n][l][m]),-1)
                    if A[m][k][m] and A[n][l][n]: acc=g_add(acc,g_mul(cx,A[m][k][m],A[n][l][n]))
            for m in R:                                                               # -2 d_m A_{l,k}^m + 2 d_l A_{n,k}^n
                if A[l][k][m]: acc=g_add(acc,g_d(cx,A[l][k][m],m),-2)
                if A[m][k][m]: acc=g_add(acc,g_d(cx,A[m][k][m],l),2)
            E[k][l]=acc
    return [[g_scal(g_add(E[k][l],E[l][k]),{0:Rg(sp.Rational(1,2))}) for l in R] for k in R]
def box_inverse(cx,S,n):
    """time-symmetric inverse d'Alembertian of the order-n part of S:  sum_k eps^(2k) d_t^(2k) Delta^(-k-1)"""
    out={}
    for (nn,w),a in S.items():
        if nn!=n: continue
        cur=a; k=0
        while w+2*k<=cx.WMAX:
            cur=s_invlap(cur); term=cur
            for _ in range(2*k): term=s_dt(term)
            key=(n,w+2*k); out[key]=s_add(out.get(key,{}),term); k+=1
    return {k:v for k,v in out.items() if v}
def solve(cx,log=print):
    """returns h^{mu nu} (graded, orders 1..NG)"""
    t0=time.time(); H=linear_field(cx); R=range(cx.D)
    for n in range(2,cx.NG+1):
        E=el_expression(cx,H)
        tr={}
        for a in R: tr=g_add(tr,E[a][a],ETA(a))
        for k in R:
            for l in range(k,cx.D):
                src=E[k][l]
                if k==l: src=g_add(src,tr,sp.Rational(-1,2)*ETA(k))               # trace reversal
                hn=box_inverse(cx,src,n)
                if hn:
                    upd=g_scal(hn,{0:Rg(-ETA(k)*ETA(l))})                           # box h_{kl} = -TR(E)_{kl}; raise indices
                    H[k][l]=g_add(H[k][l],upd)
                    if k!=l: H[l][k]=H[k][l]
        log('  order G^%d done (K=%d)  %.0fs'%(n,cx.K,time.time()-t0))
    return H
def check_linear_part(cx,H):
    """the order-1 part of the Euler-Lagrange expression must be box h_{kl} - c_d eta_{kl} box h, which vanishes away from the source"""
    E=el_expression(Ctx(cx.K,1,cx.WMAX),[[{k:v for k,v in H[a][b].items() if k[0]==1} for b in range(cx.D)] for a in range(cx.D)])
    return all(not E[k][l] for k in range(cx.D) for l in range(cx.D))
if __name__=='__main__':
    K=int(sys.argv[1]); NG=int(sys.argv[2]); WMAX=int(sys.argv[3])
    cx=Ctx(K,NG,WMAX); H=solve(cx)
    print('linear field solves the vacuum equation:',check_linear_part(cx,H))
    for (mu,nu) in ((0,0),(0,1),(1,1),(1,2))+(((4,4),(1,4)) if K else ()):
        print(mu,nu,{k:len(v) for k,v in sorted(H[mu][nu].items())})
    pickle.dump({'K':K,'NG':NG,'WMAX':WMAX,'H':[[{k:{kk:{n:str(c) for n,c in L.items()} for kk,L in v.items()} for k,v in H[a][b].items()} for b in range(cx.D)] for a in range(cx.D)]},open(sys.argv[4],'wb'))
