"""Conserved quantities of the N-body (N<=3) 2PN harmonic dynamics and a conservation test."""
import numpy as np, jax, jax.numpy as jnp
from scipy.integrate import solve_ivp
from conserved_2pn import setup
jax.config.update('jax_enable_x64', True)
def G_explicit(N, m, G=1.0):
    """explicit 2PN centre of mass, docs/pn2_conserved.md eq. (4.1)-(4.3)"""
    mj=jnp.asarray(m,dtype=jnp.float64)
    def rr(Y,a,b): return jnp.sqrt(jnp.sum((Y[a]-Y[b])**2))
    def f3(x,y,zz):
        return (9*(x+y)/(16*x*y*zz)-(x-y)**2*(x+y)/(16*x*y*zz**3)+zz**2*(x**2+y**2)/(16*x**3*y**3)
                -15*zz*(x**3+y**3)/(8*x**3*y**3)+(29*x**4-2*x**2*y**2+29*y**4)/(16*x**3*y**3))
    def Gcm(y,v,e):
        Y=y.reshape(N,3); V=v.reshape(N,3); out=jnp.zeros(3)
        for a in range(N):
            va2=V[a]@V[a]; U=0.0; w4=0.375*va2**2; vec=jnp.zeros(3)
            for b in range(N):
                if b==a: continue
                rab=rr(Y,a,b); n=(Y[a]-Y[b])/rab; nva=n@V[a]; nvb=n@V[b]
                U=U+G*mj[b]/rab
                w4=w4+G*mj[b]/rab*(19/8*va2-7/8*(V[b]@V[b])-7/4*(V[a]@V[b])-nva**2/8-nva*nvb/4+nvb**2/8)
                w4=w4+G**2*mj[b]*(-5/4*mj[a]+7/4*mj[b])/rab**2
                vec=vec-7/4*G*mj[b]*(nva+nvb)*V[a]
            oth=[b for b in range(N) if b!=a]
            for i,b in enumerate(oth):
                for c in oth[i+1:]:
                    w4=w4+G**2*mj[b]*mj[c]*f3(rr(Y,a,b),rr(Y,a,c),rr(Y,b,c))
            out=out+mj[a]*Y[a]*(1+e**2*(va2/2-U/2)+e**4*w4)+e**4*mj[a]*vec
        return out
    return Gcm
def conserved(N, m, G=1.0):
    S=setup(N,m,G); mj=S['m']; L0,L2,L4=S['L0'],S['L2'],S['L4']
    z=lambda y: jnp.zeros_like(y)
    Gcm=G_explicit(N,m,G)
    def all_(y,v,e):
        a0,a1,a2=S['accs'](y,v); p0,p2,p4,q4=S['mom'](y,v)
        zz=z(y)
        p=(p0+e**2*p2+e**4*p4).reshape(N,3); q=(e**4*q4).reshape(N,3)
        Y=y.reshape(N,3); V=v.reshape(N,3)
        P=p.sum(0); J=jnp.cross(Y,p).sum(0)+jnp.cross(V,q).sum(0)
        a=a0   # accelerations multiply q = O(e^4): Newtonian value suffices
        E=jnp.sum(p*V)+jnp.sum(q*a.reshape(N,3))-(L0(y,v,zz)+e**2*L2(y,v,zz)+e**4*L4(y,v,a0))
        return E,P,J,Gcm(y,v,e)
    def acc(y,v,e):
        a0,a1,a2=S['accs'](y,v); return a0+e**2*a1+e**4*a2
    return jax.jit(all_), jax.jit(acc)
if __name__=='__main__':
    rng=np.random.default_rng(5); y0=rng.normal(size=9)*2; v0=rng.normal(size=9)*0.4
    cons,acc=conserved(3,[3.,4.,5.]); J_=jnp.asarray
    res=[]
    for c in (10.,20.,40.,80.):
        e=1/c
        f=lambda t,s: np.concatenate([s[9:],np.asarray(acc(J_(s[:9]),J_(s[9:]),e))])
        sol=solve_ivp(f,(0,3),np.concatenate([y0,v0]),method='DOP853',rtol=1e-13,atol=1e-14,t_eval=np.linspace(0,3,31))
        Q=[cons(J_(s[:9]),J_(s[9:]),e) for s in sol.y.T]
        E=np.array([float(q[0]) for q in Q]); P=np.array([np.asarray(q[1]) for q in Q]); Jv=np.array([np.asarray(q[2]) for q in Q])
        K=np.array([np.asarray(q[3])-np.asarray(q[1])*t for q,t in zip(Q,sol.t)])
        res.append([np.abs(E-E[0]).max(),np.abs(P-P[0]).max(),np.abs(Jv-Jv[0]).max(),np.abs(K-K[0]).max()])
        print(f'c={c:g}: variation  E {res[-1][0]:.2e}  P {res[-1][1]:.2e}  J {res[-1][2]:.2e}  G-Pt {res[-1][3]:.2e}',flush=True)
    r=np.array(res); print('ratios (c -> 2c):'); print(np.round(r[:-1]/r[1:],1))
