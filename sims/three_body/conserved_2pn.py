"""Noether quantities of the N-body 2PN harmonic Fokker Lagrangian L(y,v,a):
   p_a = dL/dv_a - d/dt dL/da_a,  q_a = dL/da_a
   E = sum (v.p + a.q) - L,  P = sum p,  J = sum (y x p + v x q),  K = G - P t  with dG/dt = P.
The 2PN part of G is determined here by fitting an ansatz to  dG/dt = P  (order by order, via autodiff)."""
import numpy as np, jax, jax.numpy as jnp
from fractions import Fraction
from eom_ad import make
jax.config.update('jax_enable_x64', True)
def setup(N, m, G=1.0):
    fs=make(N); m=jnp.asarray(m,dtype=jnp.float64); mm=jnp.repeat(m,3)
    z=lambda y: jnp.zeros_like(y)
    L0=lambda y,v,a: fs[0](y,v,a,m,G); L2=lambda y,v,a: fs[1](y,v,a,m,G); L4=lambda y,v,a: fs[2](y,v,a,m,G)
    aN=lambda y: jax.grad(lambda yy: L0(yy,z(yy),z(yy)))(y)/mm
    bN=lambda y,v: jax.jvp(aN,(y,),(v,))[1]
    def EL(L):
        gy=jax.grad(L,0); gv=jax.grad(L,1); ga=jax.grad(L,2)
        def E(y,v,a,b,c):
            _,dp=jax.jvp(gv,(y,v,a),(v,a,b))
            q1=lambda y,v,a,b: jax.jvp(ga,(y,v,a),(v,a,b))[1]
            _,d2q=jax.jvp(q1,(y,v,a,b),(v,a,b,c))
            return gy(y,v,a)-dp+d2q
        return E
    E2=EL(L2); E4=EL(L4)
    def accs(y,v):
        a0=aN(y); b0=bN(y,v); c0=jax.jvp(bN,(y,v),(v,a0))[1]; zz=z(y)
        a1=E2(y,v,a0,zz,zz)/mm
        a2=(E2(y,v,a0+a1,zz,zz)-E2(y,v,a0,zz,zz)+E4(y,v,a0,b0,c0))/mm
        return a0,a1,a2
    def mom(y,v):
        """p = p0 + e^2 p2 + e^4 p4 (per particle, flattened), q4 = dL4/da"""
        a0=aN(y); b0=bN(y,v); zz=z(y)
        p0=mm*v; p2=jax.grad(L2,1)(y,v,zz)
        ga=jax.grad(L4,2)
        p4=jax.grad(L4,1)(y,v,a0)-jax.jvp(ga,(y,v,a0),(v,a0,b0))[1]
        return p0,p2,p4,ga(y,v,a0)
    return dict(L0=L0,L2=L2,L4=L4,aN=aN,bN=bN,accs=jax.jit(accs),mom=jax.jit(mom),m=m,mm=mm,N=N,G=G)
def Gbasis(N, m, G=1.0):
    """basis vector functions g_k(y,v) (each returns 3-vector) for the 2PN part of the centre of mass"""
    m=jnp.asarray(m)
    def geom(y,v):
        Y=y.reshape(N,3); V=v.reshape(N,3); return Y,V
    def r(Y,a,b): return jnp.sqrt(jnp.sum((Y[a]-Y[b])**2))
    B=[]
    def add(f): B.append(f)
    names=[]
    def mk(kind):
        def f(y,v):
            Y,V=geom(y,v); out=jnp.zeros(3)
            for a in range(N):
                va2=V[a]@V[a]
                if kind=='v4': out=out+m[a]*Y[a]*va2**2
                for b in range(N):
                    if b==a: continue
                    rab=r(Y,a,b); n=(Y[a]-Y[b])/rab; nva=n@V[a]; nvb=n@V[b]; w=G*m[a]*m[b]/rab
                    s={'va2':va2,'vb2':V[b]@V[b],'vavb':V[a]@V[b],'nva2':nva**2,'nvanvb':nva*nvb,'nvb2':nvb**2}
                    if kind in s: out=out+w*s[kind]*Y[a]
                    if kind=='G2ma': out=out+G**2*m[a]**2*m[b]/rab**2*Y[a]
                    if kind=='G2mb': out=out+G**2*m[a]*m[b]**2/rab**2*Y[a]
                    if kind=='v_nva': out=out+w*rab*nva*V[a]
                    if kind=='v_nvb': out=out+w*rab*nvb*V[a]
                    if kind=='vb_nva': out=out+w*rab*nva*V[b]
                    if kind=='vb_nvb': out=out+w*rab*nvb*V[b]
                    for c in range(N):
                        if c in (a,b): continue
                        if kind=='G2_ab_ac': out=out+G**2*m[a]*m[b]*m[c]/(rab*r(Y,a,c))*Y[a]
                        if kind=='G2_ab_bc': out=out+G**2*m[a]*m[b]*m[c]/(rab*r(Y,b,c))*Y[a]
            return out
        return f
    kinds=['v4','va2','vb2','vavb','nva2','nvanvb','nvb2','G2ma','G2mb','v_nva','v_nvb','vb_nva','vb_nvb']+(['G2_ab_ac','G2_ab_bc'] if N>=3 else [])
    return kinds,[mk(k) for k in kinds]
def fitG(N, m, nsamp=60, seed=0):
    S=setup(N,m); kinds,basis=Gbasis(N,m)
    mm=S['mm']; mj=S['m']
    def G2(y,v):   # 1PN part: sum m y (v^2/2 - U/2)
        Y=y.reshape(N,3); V=v.reshape(N,3); out=jnp.zeros(3)
        for a in range(N):
            U=sum(mj[b]/jnp.sqrt(jnp.sum((Y[a]-Y[b])**2)) for b in range(N) if b!=a)*S['G']
            out=out+mj[a]*Y[a]*((V[a]@V[a])/2-U/2)
        return out
    rng=np.random.default_rng(seed); rows=[]; rhs=[]
    DN=lambda f,y,v,a0: jax.jvp(f,(y,v),(v,a0))[1]
    for _ in range(nsamp):
        y=jnp.asarray(rng.normal(size=3*N)*2); v=jnp.asarray(rng.normal(size=3*N)*0.7)
        a0,a1,a2=S['accs'](y,v); p0,p2,p4,q4=S['mom'](y,v)
        P4=np.asarray(p4).reshape(N,3).sum(0)
        D1G2=jax.jvp(lambda vv: G2(y,vv),(v,),(a1,))[1]
        rows.append(np.stack([np.asarray(DN(f,y,v,a0)) for f in basis],axis=1)); rhs.append(P4-np.asarray(D1G2))
        # also check 1PN:  D_N G2 = P2
        if _==0:
            P2=np.asarray(p2).reshape(N,3).sum(0); print('  1PN check |D_N G2 - P2| =',np.abs(np.asarray(DN(G2,y,v,a0))-P2).max())
    A=np.concatenate(rows); b=np.concatenate(rhs)
    c,res,rk,sv=np.linalg.lstsq(A,b,rcond=None)
    print(f'  N={N}: rank {rk}/{len(kinds)}, max residual {np.abs(A@c-b).max():.2e}, scale {np.abs(b).max():.2e}')
    for k,ci in zip(kinds,c): print(f'    {k:10s} {ci:+.10f}  ~ {Fraction(ci).limit_denominator(64)}')
    return kinds,c
if __name__=='__main__':
    print('two bodies'); fitG(2,[1.5,0.7])
    print('three bodies'); fitG(3,[3.,4.,5.])
