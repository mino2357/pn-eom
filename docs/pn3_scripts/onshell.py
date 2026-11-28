"""On-shell jets of the two-body equations of motion of Blanchet, Living Rev. Relativ. (arXiv:1310.1528v6) eq. (339), generated
perturbatively in G and x = 1/c^2 from the single transcription sims/two_body/lrr339.py (used by eom_check.py).

The transcription is evaluated on symbols and split into the coefficient functions a_kn of G^k x^n by differentiation.  The solution
y(t) = y0 + v0 t + sum_km G^k x^m y_km(t) is generated order by order:
     y_KM'' = coefficient of s^K x^M of  sum_kn s^k x^n a_kn(y0 + v0 t + sum s^j x^m y_jm, v0 + sum s^j x^m y_jm')
(nested derivatives with respect to the formal variables s and x, Taylor mode in t)."""
import sys, os, math, numpy as np, sympy as sp, jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
from jax.experimental import jet
HERE=os.path.dirname(os.path.abspath(__file__))
T=9; NR=T-2
_COEF=None
def coefficient_functions():
    """a_kn(y, v, m1, m2, rp0) for both bodies (6-vector), k = 1..4, n = 0..3: the single transcription lrr339.acc1 is evaluated on symbols
       and split into the coefficients of G^k x^n (x = 1/c^2) by differentiation; nothing is transcribed a second time"""
    global _COEF
    if _COEF is not None: return _COEF
    import types, importlib
    ns=types.SimpleNamespace(sqrt=sp.sqrt,log=sp.log,pi=sp.pi)
    spec=importlib.util.spec_from_file_location('lrr339_sym',os.path.join(HERE,'../../sims/two_body/lrr339.py')); mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    mod.np=ns; mod.PI2=sp.pi**2
    ys=sp.symbols('y0:6',real=True); vs=sp.symbols('v0:6',real=True); m1,m2,G,x,rp0=sp.symbols('m1 m2 G x rp0',positive=True)
    arr=lambda z: np.array(list(z),dtype=object)
    a1=mod.acc1(arr(ys[:3]),arr(ys[3:]),arr(vs[:3]),arr(vs[3:]),m1,m2,G,1/sp.sqrt(x),3,rp0); a2=mod.acc1(arr(ys[3:]),arr(ys[:3]),arr(vs[3:]),arr(vs[:3]),m2,m1,G,1/sp.sqrt(x),3,rp0)
    comp=[sp.sympify(c) for c in list(a1)+list(a2)]; out={}
    for k in range(1,5):
        for n in range(4):
            ex=[sp.diff(c,G,k,x,n).subs({G:0,x:0})/(sp.factorial(k)*sp.factorial(n)) if n else sp.diff(c,G,k).subs({G:0,x:0})/sp.factorial(k) for c in comp]
            if all(e==0 for e in ex): out[(k,n)]=None; continue
            f=sp.lambdify([list(ys),list(vs),m1,m2,rp0],ex,modules='jax',cse=True)
            out[(k,n)]=(lambda f_: lambda yy,vv,ma,mb,r0: jnp.stack([jnp.asarray(z,dtype=jnp.float64)*jnp.ones(()) for z in f_(yy,vv,ma,mb,r0)]))(f)
    _COEF=out; return out
def onshell(y,v,m,rp0,say):
    """W[(k,mx)] (k = 1..3, mx = 0..3), their ep-derivatives at x^0 for phi = 1 and phi = -ln r, reference accelerations a[(k,n)]"""
    cf=coefficient_functions(); say('  coefficient functions of eq. (339)')
    A=lambda k,n,yy,vv: cf[(k,n)](yy,vv,m[0],m[1],rp0) if cf[(k,n)] is not None else jnp.zeros(6)
    def tjets(h):
        p,ser=jet.jet(h,(0.0,),((1.0,)+(0.0,)*(NR-2),)); return jnp.zeros((T,6)).at[2:].set(jnp.stack([p]+list(ser)))
    fac=[math.factorial(k) for k in range(T+1)]
    ypoly=lambda Wd: (lambda tau: sum(Wd[k]*tau**k/fac[k] for k in range(2,T)))
    vpoly=lambda Wd: (lambda tau: sum(Wd[k]*tau**(k-1)/fac[k-1] for k in range(2,T)))
    W={}
    for K in (1,2,3):
        for Mx in range(4):
            prev=[(k,mx) for k in range(1,K) for mx in range(Mx+1)]+([(K,mx) for mx in range(Mx)] if False else [])
            Y={t:ypoly(W[t]) for t in prev}; V={t:vpoly(W[t]) for t in prev}
            def rhs(s,x,tau,K=K,Mx=Mx,Y=Y,V=V):
                yy=y+v*tau+sum(s**k*x**mx*Y[(k,mx)](tau) for (k,mx) in Y); vv=v+sum(s**k*x**mx*V[(k,mx)](tau) for (k,mx) in V)
                return sum(s**k*x**n*A(k,n,yy,vv) for k in range(1,K+1) for n in range(Mx+1))
            def coef(tau,K=K,Mx=Mx,rhs=rhs):
                f=lambda s,x: rhs(s,x,tau)
                for _ in range(K): f=(lambda f_: lambda s,x: jax.jvp(lambda s_: f_(s_,x),(s,),(1.0,))[1])(f)
                for _ in range(Mx): f=(lambda f_: lambda s,x: jax.jvp(lambda x_: f_(s,x_),(x,),(1.0,))[1])(f)
                return f(0.0,0.0)/(fac[K]*fac[Mx])
            W[(K,Mx)]=tjets(coef)
        say(f'  on-shell jets at G^{K}')
    aN=lambda yy,vv: A(1,0,yy,vv)
    rr=lambda yy: jnp.sqrt(jnp.sum((yy[:3]-yy[3:])**2))
    Weps={}
    for tag,phi in (('c0',lambda yy: 1.0),('log',lambda yy: -jnp.log(rr(yy)))):
        aphi=lambda yy,vv,phi=phi: phi(yy)*aN(yy,vv)
        W1e=tjets(lambda tau: aphi(y+v*tau,v)); Y1,V1=ypoly(W[(1,0)]),vpoly(W[(1,0)]); Y1e,V1e=ypoly(W1e),vpoly(W1e)
        W2e=tjets(lambda tau: jax.jvp(aphi,(y+v*tau,v),(Y1(tau),V1(tau)))[1]+jax.jvp(aN,(y+v*tau,v),(Y1e(tau),V1e(tau)))[1])
        Weps[tag]={1:W1e,2:W2e}
    a={(k,n):np.asarray(A(k,n,y,v)) for k in range(1,5) for n in range(4)}
    return W,Weps,a
