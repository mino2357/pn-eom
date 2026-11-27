# Lorentz-boost covariance of the 2PN EOM:  d^2(delta y)/dt^2 = delta f,  delta y_a = -w t + (w.y_a) v_a / c^2
import numpy as np, jax, jax.numpy as jnp, time
from eom_ad import make, eom
def test(N, m, y, v, w, label):
    fs=make(N); acc=eom(N,fs,m)
    def f(y,v,e,order):
        a0,a1,a2=acc(y,v,e)
        return a0+(e**2*a1 if order>=1 else 0)+(e**4*a2 if order>=2 else 0)
    W=jnp.tile(jnp.asarray(w),N)
    def resid(c,order):
        e=1.0/c
        F=lambda yy,vv: f(yy,vv,e,order)
        a=F(y,v); adot=jax.jvp(F,(y,v),(v,a))[1]
        wy=jnp.repeat((y.reshape(N,3)@jnp.asarray(w)),3); wv=jnp.repeat((v.reshape(N,3)@jnp.asarray(w)),3); wa=jnp.repeat((a.reshape(N,3)@jnp.asarray(w)),3)
        dy=e**2*wy*v; dv=-W+e**2*(wv*v+wy*a)
        lhs=e**2*(wa*v+2*wv*a+wy*adot)
        rhs=jax.jvp(F,(y,v),(dy,dv))[1]
        return float(jnp.abs(lhs-rhs).max())
    print(label)
    for order,name in [(0,'Newton only'),(1,'through 1PN'),(2,'through 2PN')]:
        rs=[resid(c,order) for c in (10.,20.,40.,80.)]
        print('  %-12s residual at c=10,20,40,80: '%name+'  '.join('%.3e'%r for r in rs)+'   ratios: '+'  '.join('%.1f'%(rs[i]/rs[i+1]) for i in range(3)))
rng=np.random.default_rng(3)
w=np.array([0.3,-0.5,0.4])
test(2,[1.5,0.7],jnp.asarray(rng.normal(size=6)*2),jnp.asarray(rng.normal(size=6)*0.5),w,'N=2')
test(3,[3.,4.,5.],jnp.asarray(rng.normal(size=9)*2),jnp.asarray(rng.normal(size=9)*0.5),w,'N=3 (G^3 three-body definite integral K omitted: static, does not enter at this order)')
