"""N-body equations of motion (Newton, 1PN, 2PN) and conserved energy from the harmonic-gauge Fokker Lagrangian.
Automatic differentiation (JAX) of the Lagrangian built symbolically in fokker_L.py.  Units: G = 1 unless given."""
import numpy as np, jax, jax.numpy as jnp
from eom_ad import make
jax.config.update('jax_enable_x64', True)
def system(N,m,G=1.0):
    fs=make(N)
    m=jnp.asarray(m,dtype=jnp.float64); mm=jnp.repeat(m,3)
    L0,L2,L4=[(lambda f:(lambda y,v,a: f(y,v,a,m,G)))(f) for f in fs]
    z=lambda y: jnp.zeros_like(y)
    def EL(L):
        gy=jax.grad(L,0); gv=jax.grad(L,1); ga=jax.grad(L,2)
        def E(y,v,a,b,c):
            _,dp=jax.jvp(gv,(y,v,a),(v,a,b))
            q1=lambda y,v,a,b: jax.jvp(ga,(y,v,a),(v,a,b))[1]
            _,d2q=jax.jvp(q1,(y,v,a,b),(v,a,b,c))
            return gy(y,v,a)-dp+d2q
        return E
    E2=EL(L2); E4=EL(L4)
    aN=lambda y: jax.grad(lambda yy: L0(yy,z(yy),z(yy)))(y)/mm
    bN=lambda y,v: jax.jvp(aN,(y,),(v,))[1]
    def acc(y,v,e,order=2):
        a0=aN(y); b0=bN(y,v); c0=jax.jvp(bN,(y,v),(v,a0))[1]; zz=z(y)
        a1=E2(y,v,a0,zz,zz)/mm
        a2=(E2(y,v,a0+a1,zz,zz)-E2(y,v,a0,zz,zz)+E4(y,v,a0,b0,c0))/mm
        return a0+jnp.where(order>=1,1.0,0.0)*e**2*a1+jnp.where(order>=2,1.0,0.0)*e**4*a2
    def energy(y,v,e):
        a0=aN(y); b0=bN(y,v); zz=z(y)
        a1=E2(y,v,a0,zz,zz)/mm
        E0=jnp.dot(v,jax.grad(L0,1)(y,v,zz))-L0(y,v,zz)
        E2_=jnp.dot(v,jax.grad(L2,1)(y,v,zz))-L2(y,v,zz)
        gv4=jax.grad(L4,1); ga4=jax.grad(L4,2)
        dq=jax.jvp(ga4,(y,v,a0),(v,a0,b0))[1]
        E4_=jnp.dot(v,gv4(y,v,a0)-dq)+jnp.dot(a0,ga4(y,v,a0))-L4(y,v,a0)
        return E0+e**2*E2_+e**4*E4_
    return jax.jit(acc), jax.jit(energy)
