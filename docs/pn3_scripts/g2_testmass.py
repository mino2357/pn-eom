"""Test-mass check of the O(G^2) pair terms (coefficient of G^2 m_a^2 m_b): body a heavy, moving with constant velocity V;
body b a test particle.  Its motion is a geodesic of the boosted Schwarzschild metric in harmonic coordinates
   rest frame:  g_00 = -(R-M)/(R+M),  g_ij = (1+M/R)^2 (delta_ij - n_i n_j) + (R+M)/(R-M) n_i n_j,   M = G m_a/c^2.
The O(M^2) part of  -c^2 sqrt(-g_{mu nu} v^mu v^nu/c^2), PN-expanded, must have the same Euler-Lagrange expression (for particle b).
Usage: python3 g2_testmass.py g2.pkl"""
import sys, pickle, numpy as np, sympy as sp, jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
import g2
from g2_check import pair_fn, ELgen, highest
e=g2.e; R_=sp.Rational
def test_lagrangian(nmax):
    """{order: expr(rho, V, v)}: coefficient of G^2 m_a^2 of L_b/m_b at eps^order, rho = y_b - y_a.
       All series in eps are truncated order by order (lists of coefficients of eps^0..eps^n)."""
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
    gm1=ser(sp.expand(sp.series(((1-x)**R_(-1,2)-1)/x,x,0,n//2+2).removeO().subs(x,e**2*V2)*e**2))      # (gamma-1)/V^2
    X=[add(const(rho[i]),sc(rV*V[i],gm1)) for i in range(3)]
    y=mul(mul(gam,gam),ser(e**2*rV**2))               # R^2 = q + y,  q = rho^2
    def Rpow(p):                                       # (q+y)^p = q^p sum_k binom(p,k) (y/q)^k
        out=const(0); yk=const(1)
        for k in range(n//2+1):
            out=add(out,sc(sp.binomial(p,k)*q**(p-k),yk)); yk=mul(yk,y)
        return out
    R1=Rpow(R_(-1,2)); R2=Rpow(-1); R4=Rpow(-2)
    Lam=[[const(0)]*4 for _ in range(4)]; Lam[0][0]=gam
    egam=[sp.Integer(0)]+gam[:-1]                      # eps*gamma
    for i in range(3):
        Lam[0][i+1]=sc(-V[i],egam); Lam[i+1][0]=sc(-V[i],egam)
        for j in range(3): Lam[i+1][j+1]=add(const(1 if i==j else 0),sc(V[i]*V[j],gm1))
    u=[const(1)]+[[sp.Integer(0),v[i]]+[sp.Integer(0)]*(n-1) for i in range(3)]
    w=[add(*[mul(Lam[al][mu],u[mu]) for mu in range(4)]) for al in range(4)]        # Lambda u
    Xw=add(*[mul(X[i],w[i+1]) for i in range(3)]); ww=add(*[mul(w[i+1],w[i+1]) for i in range(3)]); w00=mul(w[0],w[0])
    Q1=sc(-1,add(mul(sc(2,R1),w00),mul(sc(2,R1),ww)))
    Q2=sc(-1,add(mul(sc(-2,R2),w00),mul(R2,ww),mul(R4,mul(Xw,Xw))))
    gv=binom(R_(-1,2),v2); gv3=binom(R_(-3,2),v2)
    L=add(sc(-R_(1,2),mul(Q2,gv)),sc(R_(1,8),mul(mul(Q1,Q1),gv3)))                  # coefficient of M^2 of -sqrt(Q);  M^2/eps^2 = G^2 m^2 eps^2
    return {k:L[k-2].subs(q,r2) for k in range(2,nmax+1,2)},(rho,V,v)
if __name__=='__main__':
    out=pickle.load(open(sys.argv[1],'rb'))
    if 'finite' in out:      # dimensional regularization: L = finite + pole*(1/ep - 2 ln D); the constant multiplying the pole is arbitrary
        cst=float(sys.argv[2]) if len(sys.argv)>2 else 0.0
        out={k:out['finite'][k]+out['pole'][k]*(cst-2*sp.log(g2.Dn)) for k in out['finite']}
    nmax=max(out)
    Lt,(rho,V,v)=test_lagrangian(nmax)
    rng=np.random.default_rng(3)
    for order in sorted(out):
        K=highest(out[order]); T=2*max(K,1)+1
        P=pair_fn(out[order],K)
        Lnew=lambda J: P(J[:,:3],J[:,3:])
        f=sp.lambdify([list(rho),list(V),list(v)],Lt[order],modules='jax')
        Lref=lambda J: f(J[0,3:]-J[0,:3],J[1,:3],J[1,3:])
        for static in (True,False):
            J=np.array(rng.normal(size=(T,6))); J[2:,:3]=0
            if static: J[1,:3]=0
            J=jnp.asarray(J)
            En=ELgen(Lnew,K)(J)[3:]; Er=ELgen(Lref,1)(J)[3:]
            print(f'eps^{order}, heavy body {"at rest" if static else "moving uniformly"}: max |EL_b(pair term) - EL_b(geodesic)| = {float(jnp.abs(En-Er).max()):.1e}   scale {float(jnp.abs(Er).max()):.1e}',flush=True)
