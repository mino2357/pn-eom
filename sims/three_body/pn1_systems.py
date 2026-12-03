"""Three 1PN dynamical systems for N bodies (G=1 by default):
 (A) order-reduced EIH equations  a = a_N + a_1/c^2            (explicit ODE in (y,v))
 (B) exact Euler-Lagrange equations of L = L0 + L2/c^2          (M(y,v) a = F(y,v))
 (C) Hamilton's equations of H = H0 + H2/c^2,  H2 = -L2(y, p/m) (canonical ODE in (y,p))
and their conserved quantities."""
import numpy as np, jax, jax.numpy as jnp
from eom_ad import make
jax.config.update('jax_enable_x64', True)
def systems(N, m, G=1.0):
    fs=make(N)
    m=jnp.asarray(m,dtype=jnp.float64); mm=jnp.repeat(m,3)
    z=lambda y: jnp.zeros_like(y)
    L0=lambda y,v: fs[0](y,v,z(y),m,G); L2=lambda y,v: fs[1](y,v,z(y),m,G)
    L=lambda y,v,e: L0(y,v)+e**2*L2(y,v)
    aN=lambda y: jax.grad(L0,0)(y,z(y))/mm
    # (A)
    def accA(y,v,e):
        a0=aN(y)
        gv=jax.grad(L2,1); gy=jax.grad(L2,0)
        dp=jax.jvp(gv,(y,v),(v,a0))[1]
        return a0+e**2*(gy(y,v)-dp)/mm
    # (B)
    def accB(y,v,e):
        Lf=lambda yy,vv: L(yy,vv,e)
        gv=jax.grad(Lf,1)
        M=jax.jacfwd(gv,1)(y,v)
        rhs=jax.grad(Lf,0)(y,v)-jax.jvp(lambda yy: gv(yy,v),(y,),(v,))[1]
        return jnp.linalg.solve(M,rhs), jnp.linalg.eigvalsh(M).min()
    def energyL(y,v,e):
        Lf=lambda vv: L(y,vv,e)
        return jnp.dot(v,jax.grad(Lf)(v))-Lf(v)
    def momL(y,v,e): return jax.grad(lambda vv: L(y,vv,e))(v)
    # (C)
    H=lambda y,p,e: (jnp.sum(p*p/mm)/2-(L0(y,z(y))) - e**2*L2(y,p/mm))
    def rhsC(y,p,e): return jax.grad(H,1)(y,p,e), -jax.grad(H,0)(y,p,e)
    # centre-of-mass integral  G = sum m y (1 + (v^2/2 - U/2)/c^2)
    def U(y):
        Y=y.reshape(N,3); d=Y[:,None,:]-Y[None,:,:]; r=jnp.sqrt((d**2).sum(-1)+jnp.eye(N))
        return ((G*m[None,:]/r)*(1-jnp.eye(N))).sum(1)
    def Gcm(y,v,e):
        Y=y.reshape(N,3); Vv=v.reshape(N,3)
        w=m*(1+e**2*((Vv**2).sum(1)/2-U(y)/2))
        return (w[:,None]*Y).sum(0)
    return dict(accA=jax.jit(accA),accB=jax.jit(accB),energyL=jax.jit(energyL),momL=jax.jit(momL),
                H=jax.jit(H),rhsC=jax.jit(rhsC),Gcm=jax.jit(Gcm),aN=jax.jit(aN))
