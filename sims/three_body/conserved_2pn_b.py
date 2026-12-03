import numpy as np, jax, jax.numpy as jnp
from conserved_2pn import setup
jax.config.update('jax_enable_x64', True)
R_=lambda a,b: a/b
def build_G(N, m, G=1.0):
    S=setup(N,m,G); mj=S['m']
    def rr(Y,a,b): return jnp.sqrt(jnp.sum((Y[a]-Y[b])**2))
    def G2(y,v):
        Y=y.reshape(N,3); V=v.reshape(N,3); out=jnp.zeros(3)
        for a in range(N):
            U=sum(G*mj[b]/rr(Y,a,b) for b in range(N) if b!=a)
            out=out+mj[a]*Y[a]*((V[a]@V[a])/2-U/2)
        return out
    def G4vel(y,v):
        """velocity-dependent 2PN part (coefficients fixed by the two-body fit)"""
        Y=y.reshape(N,3); V=v.reshape(N,3); out=jnp.zeros(3)
        for a in range(N):
            va2=V[a]@V[a]; out=out+0.375*mj[a]*va2**2*Y[a]
            for b in range(N):
                if b==a: continue
                rab=rr(Y,a,b); n=(Y[a]-Y[b])/rab; nva=n@V[a]; nvb=n@V[b]; w=G*mj[a]*mj[b]/rab
                out=out+w*Y[a]*(19/8*va2-7/8*(V[b]@V[b])-7/4*(V[a]@V[b])-nva**2/8-nva*nvb/4+nvb**2/8)
                out=out+w*rab*(-7/4)*(nva+nvb)*V[a]
        return out
    DN=lambda f,y,v,a0: jax.jvp(f,(y,v),(v,a0))[1]
    def Rfun(y,v):
        a0,a1,a2=S['accs'](y,v); p0,p2,p4,q4=S['mom'](y,v)
        P4=p4.reshape(N,3).sum(0)
        D1G2=jax.jvp(lambda vv: G2(y,vv),(v,),(a1,))[1]
        return P4-D1G2-DN(G4vel,y,v,a0)
    Gstat=lambda y: -Rfun(y,y)                      # Euler: homogeneous of degree -1
    G4=lambda y,v: G4vel(y,v)+Gstat(y)
    def check(y,v):
        a0,a1,a2=S['accs'](y,v); p0,p2,p4,q4=S['mom'](y,v)
        lhs=DN(G4,y,v,a0)+jax.jvp(lambda vv: G2(y,vv),(v,),(a1,))[1]
        return jnp.abs(lhs-p4.reshape(N,3).sum(0)).max(), jnp.abs(p4).max()
    return S,G2,G4,Gstat,check
if __name__=='__main__':
    rng=np.random.default_rng(1)
    for N,m in ((2,[1.5,0.7]),(3,[3.,4.,5.])):
        S,G2,G4,Gstat,check=build_G(N,m)
        for _ in range(3):
            y=jnp.asarray(rng.normal(size=3*N)*2); v=jnp.asarray(rng.normal(size=3*N)*0.7)
            r,s=check(y,v); print(f'N={N}: |D_t G - P| at 2PN order = {float(r):.2e}   (scale {float(s):.2e})')
        if N==2:
            Y=np.asarray(y).reshape(2,3); r12=np.linalg.norm(Y[0]-Y[1]); m1,m2=m
            ref=sum(mm*Yv*(-5/4*mm*mo+7/4*mo**2)/r12**2 for mm,mo,Yv in ((m1,m2,Y[0]),(m2,m1,Y[1])))
            print('   two-body static part vs  m_a y_a G^2 m_b(-5/4 m_a + 7/4 m_b)/r^2 :',np.abs(np.asarray(Gstat(y))-ref).max())
