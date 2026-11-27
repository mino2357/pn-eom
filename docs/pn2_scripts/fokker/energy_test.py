import numpy as np, jax, jax.numpy as jnp, time
from scipy.integrate import solve_ivp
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
if __name__=='__main__':
    rng=np.random.default_rng(3); rng.normal(size=12)
    y0=rng.normal(size=9)*2; v0=rng.normal(size=9)*0.5
    m=[3.,4.,5.]
    acc,energy=system(3,m)
    print('min separation', min(np.linalg.norm(y0[3*i:3*i+3]-y0[3*j:3*j+3]) for i in range(3) for j in range(i)))
    for order in (1,2):
        out=[]
        for c in (10.,20.,40.):
            e=1/c
            f=lambda t,s: np.concatenate([s[9:],np.asarray(acc(jnp.asarray(s[:9]),jnp.asarray(s[9:]),e,order))])
            sol=solve_ivp(f,(0,1.0),np.concatenate([y0,v0]),method='DOP853',rtol=1e-12,atol=1e-14,t_eval=np.linspace(0,1,21))
            E=np.array([float(energy(jnp.asarray(s[:9]),jnp.asarray(s[9:]),e)) for s in sol.y.T])
            out.append(np.abs(E-E[0]).max())
        print('EOM through %dPN: max |E(t)-E(0)| at c=10,20,40:'%order,'  '.join('%.3e'%o for o in out),'  ratios','  '.join('%.1f'%(out[i]/out[i+1]) for i in range(2)))
