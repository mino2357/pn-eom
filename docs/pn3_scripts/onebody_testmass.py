"""Test of the sectors G^n m_a^n m_b (onebody_eval.py) for a uniformly moving body a: the Lagrangian of b must be the geodesic
Lagrangian of the boosted Schwarzschild metric in harmonic coordinates,
   g_00 = -(R-M)/(R+M) = -1 + 2u - 2u^2 + 2u^3 - 2u^4,   g_ij = (1+u)^2 delta_ij + (u^2 + 2u^3 + 2u^4) n_i n_j,   u = M/R,
possibly up to a change of harmonic coordinates (see docs/fokker_3pn.md section 9.8).
Usage: python3 onebody_testmass.py onebody.pkl"""
import sys, pickle, numpy as np, sympy as sp, jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
import g2
from g2_check import ELgen, highest
e=g2.e; R_=sp.Rational
def geodesic(nmax,NM):
    """{(n, order): expr(rho, V, v)}: coefficient of (G m_a)^n of L_b/m_b at eps^order, rho = y_b - y_a, V = velocity of a"""
    rho=sp.symbols('r0:3'); V=sp.symbols('V0:3'); v=sp.symbols('v0:3'); x=sp.Symbol('x'); q=sp.Symbol('q',positive=True)
    V2=sum(c*c for c in V); rV=sum(a*b for a,b in zip(rho,V)); r2=sum(c*c for c in rho); v2=sum(c*c for c in v)
    n=nmax+2
    ser=lambda z: [sp.expand(z).coeff(e,k) for k in range(n+1)]
    mul=lambda a,b: [sp.expand(sum(a[i]*b[k-i] for i in range(k+1) if a[i]!=0 and b[k-i]!=0)) for k in range(n+1)]
    add=lambda *L: [sp.expand(sum(z[k] for z in L)) for k in range(n+1)]
    sc=lambda c,a: [sp.expand(c*z) for z in a]
    const=lambda c: [sp.sympify(c)]+[sp.Integer(0)]*n
    binom=lambda p,arg: ser(sp.series((1-x)**p,x,0,n//2+2).removeO().subs(x,e**2*arg))
    gam=binom(R_(-1,2),V2)
    gm1=ser(sp.expand(sp.series(((1-x)**R_(-1,2)-1)/x,x,0,n//2+2).removeO().subs(x,e**2*V2)*e**2))
    X=[add(const(rho[i]),sc(rV*V[i],gm1)) for i in range(3)]
    y=mul(mul(gam,gam),ser(e**2*rV**2))
    def Rpow(p):
        out=const(0); yk=const(1)
        for k in range(n//2+1):
            out=add(out,sc(sp.binomial(p,k)*q**(p-k),yk)); yk=mul(yk,y)
        return out
    Lam=[[const(0)]*4 for _ in range(4)]; Lam[0][0]=gam; egam=[sp.Integer(0)]+gam[:-1]
    for i in range(3):
        Lam[0][i+1]=sc(-V[i],egam); Lam[i+1][0]=sc(-V[i],egam)
        for j in range(3): Lam[i+1][j+1]=add(const(1 if i==j else 0),sc(V[i]*V[j],gm1))
    u=[const(1)]+[[sp.Integer(0),v[i]]+[sp.Integer(0)]*(n-1) for i in range(3)]
    w=[add(*[mul(Lam[al][mu],u[mu]) for mu in range(4)]) for al in range(4)]
    Xw=add(*[mul(X[i],w[i+1]) for i in range(3)]); ww=add(*[mul(w[i+1],w[i+1]) for i in range(3)]); w00=mul(w[0],w[0]); Xw2=mul(Xw,Xw)
    c00={1:2,2:-2,3:2,4:-2}; cdel={1:2,2:1,3:0,4:0}; cnn={1:0,2:1,3:2,4:2}
    Q={0:[sp.Integer(1),sp.Integer(0),-v2]+[sp.Integer(0)]*(n-2)}
    for j in range(1,NM+1):                       # Q_j: coefficient of M^j of -g_{mu nu} u^mu u^nu
        t=mul(sc(c00[j],Rpow(R_(-j,2))),w00)
        if cdel[j]: t=add(t,mul(sc(cdel[j],Rpow(R_(-j,2))),ww))
        if cnn[j]: t=add(t,mul(sc(cnn[j],Rpow(R_(-j-2,2))),Xw2))
        Q[j]=sc(-1,t)
    # -sqrt(Q) as a polynomial in M (truncated at M^NM): -sqrt(Q0) * sum_k binom(1/2,k) (sum_j M^j Q_j/Q0)^k
    gv=binom(R_(-1,2),v2)                          # 1/sqrt(Q0)
    Y={j:mul(mul(Q[j],gv),gv) for j in range(1,NM+1)}       # Q_j/Q0
    S={0:const(1)}; P={0:const(1)}
    for k in range(1,NM+1):
        newP={}
        for a,pa in P.items():
            for j,yj in Y.items():
                if a+j<=NM: newP[a+j]=add(newP.get(a+j,const(0)),mul(pa,yj))
        P=newP
        for a,pa in P.items(): S[a]=add(S.get(a,const(0)),sc(sp.binomial(R_(1,2),k),pa))
    gvi=binom(R_(1,2),v2); out={}
    for j in range(1,NM+1):
        Lj=sc(-1,mul(S[j],gvi))                    # coefficient of M^j of -sqrt(Q);  M^j/eps^2 = (G m)^j eps^(2j-2)
        for k in range(n+1):
            order=k+2*j-2
            if order<=nmax and Lj[k]!=0: out[(j,order)]=Lj[k].subs(q,r2)
    return out,(rho,V,v)
def fn(expr,K):
    d=[g2.A[0][i]-g2.B[0][i] for i in range(3)]
    ex=expr.subs(g2.Dn,sp.sqrt(sum(g2.dvec[i]**2 for i in range(3)))).subs({g2.dvec[i]:d[i] for i in range(3)})
    args=[[g2.A[n][i] for n in range(K+1) for i in range(3)],[g2.B[n][i] for n in range(K+1) for i in range(3)]]
    f=sp.lambdify(args,ex,modules='jax',cse=True)
    return lambda J: f(J[:K+1,:3].reshape(-1),J[:K+1,3:].reshape(-1))
if __name__=='__main__':
    ob=pickle.load(open(sys.argv[1],'rb')); NM=max(k[0] for k in ob); nmax=max(k[1] for k in ob)
    geo,(rho,V,v)=geodesic(nmax,NM); rng=np.random.default_rng(3); load=lambda s: sp.sympify(s,locals={'D':g2.Dn})
    for key in sorted(ob):
        n,order=key
        if n<2 or key not in geo: continue
        fin=load(ob[key]['finite']); pole=load(ob[key]['pole'])
        new=fin-n*pole*sp.log(g2.Dn); K=max(highest(new),1); T=2*K+1
        f=sp.lambdify([list(rho),list(V),list(v)],geo[key],modules='jax'); Lref=lambda J: f(J[0,3:]-J[0,:3],J[1,:3],J[1,3:])
        for static in (True,False):
            J=np.array(rng.normal(size=(T,6))); J[2:,:3]=0
            if static: J[1,:3]=0
            J=jnp.asarray(J)
            En=ELgen(fn(new,K),K)(J)[3:]; Er=ELgen(Lref,1)(J)[3:]; msg=''
            if pole!=0:
                Ep=ELgen(fn(pole,K),K)(J)[3:]; diff=np.asarray(En-Er); ep_=np.asarray(Ep)
                if np.abs(ep_).max()>1e-12:
                    c0=float(diff@ep_/(ep_@ep_)); msg=f';  pole EL {np.abs(ep_).max():.1e}, best c0 = {c0:.6f}, residual after removing c0*pole: {np.abs(diff-c0*ep_).max():.1e}'
                else: msg=';  EL of the pole part vanishes'
            print(f'G^{n}, c^-{order}, a {"at rest" if static else "moving uniformly"}: max |EL_b - EL_b(geodesic)| = {float(jnp.abs(En-Er).max()):.1e} (scale {float(jnp.abs(Er).max()):.1e})'+msg,flush=True)
