"""Compare the O(G^2) pair terms from g2.py with the O(G^2) part of the 2PN Fokker Lagrangian (sims/three_body/fokker_L.py):
generalized Euler-Lagrange expressions for arbitrary jets must coincide (the Lagrangians may differ by a total derivative).
Usage: python3 g2_check.py g2.pkl"""
import sys, pickle, numpy as np, sympy as sp, jax, jax.numpy as jnp
sys.path.insert(0,'../../sims/three_body')
jax.config.update('jax_enable_x64', True)
import g2
def pair_fn(expr,K):
    """callable P(Ja,Jb): coefficient of G^2 m_a^2 m_b, jets arrays of shape (K+1,3)"""
    d=[g2.A[0][i]-g2.B[0][i] for i in range(3)]
    ex=expr.subs(g2.Dn,sp.sqrt(sum(g2.dvec[i]**2 for i in range(3)))).subs({g2.dvec[i]:d[i] for i in range(3)})
    args=[[g2.A[n][i] for n in range(K+1) for i in range(3)],[g2.B[n][i] for n in range(K+1) for i in range(3)]]
    f=sp.lambdify(args,ex,modules='jax')
    return lambda Ja,Jb: f(Ja[:K+1].reshape(-1),Jb[:K+1].reshape(-1))
def two_body(expr,K,m):
    P=pair_fn(expr,K)
    return lambda J: m[0]**2*m[1]*P(J[:,:3],J[:,3:])+m[1]**2*m[0]*P(J[:,3:],J[:,:3])
def ELgen(L,K):
    """sum_n (-D)^n dL/dJ[n],  J of shape (T,6) with T >= 2K+1"""
    def shift(J): return jnp.concatenate([J[1:],jnp.zeros((1,J.shape[1]))])
    def Dop(f): return lambda J: jax.jvp(f,(J,),(shift(J),))[1]
    def E(J):
        tot=0
        for n in range(K+1):
            f=(lambda n: lambda J: jax.grad(L)(J)[n])(n)
            for _ in range(n): f=Dop(f)
            tot=tot+(-1)**n*f(J)
        return tot
    return E
def highest(expr):
    return max([0]+[n for n in range(g2.NJ+1) if any(expr.has(s) for s in g2.A[n]+g2.B[n])])
if __name__=='__main__':
    out=pickle.load(open(sys.argv[1],'rb'))
    from eom_ad import make
    fs=make(2); m=jnp.asarray([1.3,0.7]); rng=np.random.default_rng(0)
    for order,n in ((2,1),(4,2)):
        if order not in out: continue
        K=highest(out[order]); print(f'order eps^{order}: highest time derivative in L = {K}')
        Lnew=two_body(out[order],K,m)
        Lold=lambda J: 0.5*jax.grad(jax.grad(lambda G: fs[n](J[0],J[1],J[2],m,G)))(0.0)
        T=2*max(K,2)+1
        for _ in range(2):
            J=jnp.asarray(rng.normal(size=(T,6)))
            En=ELgen(Lnew,K)(J); Eo=ELgen(Lold,2)(J)
            print(f'   max |EL(new) - EL(2PN Fokker, G^2 part)| = {float(jnp.abs(En-Eo).max()):.1e}    scale {float(jnp.abs(Eo).max()):.1e}')
