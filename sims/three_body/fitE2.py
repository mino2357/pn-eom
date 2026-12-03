"""Two-body 2PN energy  E4 = sum(v.p4 + a_N.q4) - L4  written out explicitly (fit of rational coefficients),
and a check that L4 is linear in the accelerations."""
import numpy as np, jax, jax.numpy as jnp
from fractions import Fraction
from conserved_2pn import setup
jax.config.update('jax_enable_x64', True)
def E4fun(S):
    N=S['N']
    def E4(y,v):
        a0=S['aN'](y); p0,p2,p4,q4=S['mom'](y,v)
        return jnp.sum(p4*v)+jnp.sum(q4*a0)-S['L4'](y,v,a0)
    return E4
V4=['nva^4','nva^3 nvb','nva^2 nvb^2','nva^2 va2','nvb^2 va2','nva^2 vavb','nva nvb va2','nva nvb vavb','va2^2','va2 vb2','va2 vavb','vavb^2']
V2=['nva^2','nva nvb','nvb^2','va2','vavb','vb2']
def feats(y,v,m,G=1.0):
    Y=y.reshape(2,3); V=v.reshape(2,3); out=np.zeros(1+len(V4)+len(V2)+2)
    for a,b in ((0,1),(1,0)):
        d=Y[a]-Y[b]; r=np.linalg.norm(d); n=d/r
        s=dict(nva=n@V[a],nvb=n@V[b],va2=V[a]@V[a],vb2=V[b]@V[b],vavb=V[a]@V[b])
        ev=lambda k: eval(k.replace('^','**').replace(' ','*'),{},s)
        row=[m[a]*s['va2']**3]+[G*m[a]*m[b]/r*ev(k) for k in V4]+[G**2*m[a]**2*m[b]/r**2*ev(k) for k in V2]
        row+=[G**3*m[a]**3*m[b]/r**3, G**3*m[a]**2*m[b]**2/r**3]
        out+=np.array(row)
    return out
if __name__=='__main__':
    rng=np.random.default_rng(3); A=[]; b=[]
    for trial in range(6):
        m=rng.uniform(0.5,2.0,size=2); S=setup(2,m); E4=jax.jit(E4fun(S))
        if trial==0:
            y=jnp.asarray(rng.normal(size=6)); v=jnp.asarray(rng.normal(size=6)); a=jnp.asarray(rng.normal(size=6))
            H=jax.hessian(S['L4'],2)(y,v,a); print('max |d^2 L4/da da| =',float(jnp.abs(H).max()))
            S3=setup(3,[3.,4.,5.]); y3=jnp.asarray(rng.normal(size=9)); v3=jnp.asarray(rng.normal(size=9)); a3=jnp.asarray(rng.normal(size=9))
            print('  N=3:',float(jnp.abs(jax.hessian(S3['L4'],2)(y3,v3,a3)).max()))
        for _ in range(12):
            y=rng.normal(size=6)*2; v=rng.normal(size=6)*0.7
            A.append(feats(y,v,m)); b.append(float(E4(jnp.asarray(y),jnp.asarray(v))))
    A=np.array(A); b=np.array(b); c,_,rk,_=np.linalg.lstsq(A,b,rcond=None)
    names=['m_a v_a^6']+['(G m_a m_b/r) '+k for k in V4]+['(G^2 m_a^2 m_b/r^2) '+k for k in V2]+['G^3 m_a^3 m_b/r^3','G^3 m_a^2 m_b^2/r^3']
    print(f'rank {rk}/{len(names)}  max residual {np.abs(A@c-b).max():.2e}  scale {np.abs(b).max():.2e}')
    for k,ci in zip(names,c): print(f'  {k:32s} {ci:+.10f} ~ {Fraction(ci).limit_denominator(64)}')
