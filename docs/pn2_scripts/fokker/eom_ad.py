"""Numerical N-body 2PN equations of motion from the harmonic Fokker Lagrangian via automatic differentiation."""
import sympy as sp, numpy as np, jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
from fokker_L import build, G as Gs, e as es, t
def make(N, tnc=None):
    ms=sp.symbols('m0:%d'%N,positive=True)
    X=[[sp.Function(f'x{a}{c}')(t) for c in 'xyz'] for a in range(N)]
    L0,L2,L4=build(N,list(ms),X,tnc=tnc)
    ys=sp.symbols('y0:%d'%(3*N)); vs=sp.symbols('v0:%d'%(3*N)); as_=sp.symbols('a0:%d'%(3*N))
    rep={}
    for a in range(N):
        for k in range(3):
            f=X[a][k]; i=3*a+k
            rep[sp.diff(f,t,2)]=as_[i]; rep[sp.diff(f,t)]=vs[i]
    rep2={X[a][k]:ys[3*a+k] for a in range(N) for k in range(3)}
    fs=[]
    for L in (L0,L2,L4):
        ex=L.subs(rep).subs(rep2)
        fs.append(sp.lambdify([ys,vs,as_,ms,Gs],ex,modules='jax',cse=True))
    return fs
def eom(N, fs, m, G=1.0):
    m=jnp.asarray(m,dtype=jnp.float64)
    L0,L2,L4=[(lambda f: (lambda y,v,a: f(y,v,a,m,G)))(f) for f in fs]
    mm=jnp.repeat(m,3)
    def EL(L):
        gy=jax.grad(L,0); gv=jax.grad(L,1); ga=jax.grad(L,2)
        def E(y,v,a,b,c):
            _,dp=jax.jvp(gv,(y,v,a),(v,a,b))
            q1=lambda y,v,a,b: jax.jvp(ga,(y,v,a),(v,a,b))[1]
            _,d2q=jax.jvp(q1,(y,v,a,b),(v,a,b,c))
            return gy(y,v,a)-dp+d2q
        return E
    E2=EL(L2); E4=EL(L4)
    z=lambda y: jnp.zeros_like(y)
    aN=lambda y: jax.grad(lambda yy: L0(yy,z(yy),z(yy)))(y)/mm
    def acc(y,v,e):
        a0=aN(y)
        b0=jax.jvp(aN,(y,),(v,))[1]
        bfun=lambda yy,vv: jax.jvp(aN,(yy,),(vv,))[1]
        c0=jax.jvp(bfun,(y,v),(v,a0))[1]
        zz=z(y)
        a1=E2(y,v,a0,zz,zz)/mm
        a2=(E2(y,v,a0+a1,zz,zz)-E2(y,v,a0,zz,zz)+E4(y,v,a0,b0,c0))/mm
        return a0,a1,a2
    return jax.jit(acc)
if __name__=='__main__':
    import time
    t0=time.time(); fs=make(2); acc=eom(2,fs,[1.5,5/7]); 
    y=jnp.array([0.,0,0,-2,-3,-6]); v=jnp.array([0.3,-0.2,0.5,-0.4,0.1,0.25])
    a0,a1,a2=acc(y,v,1.0); print('built',time.time()-t0)
    # reference eq (7.3)
    def ref(m1,m2,n,va,vb,r):
        d=np.dot; nv1,nv2=d(n,va),d(n,vb); v12=va-vb; v1s,v2s,v1v2=d(va,va),d(vb,vb),d(va,vb)
        c2=(5*m1*m2/r**3+4*m2**2/r**3+m2/r**2*(1.5*nv2**2-v1s+4*v1v2-2*v2s))*n+m2/r**2*(4*nv1-3*nv2)*v12
        c4n=(-57/4*m1**2*m2/r**4-69/2*m1*m2**2/r**4-9*m2**3/r**4+m2/r**2*(-15/8*nv2**4+1.5*nv2**2*v1s-6*nv2**2*v1v2-2*v1v2**2+4.5*nv2**2*v2s+4*v1v2*v2s-2*v2s**2)
             +m1*m2/r**3*(39/2*nv1**2-39*nv1*nv2+17/2*nv2**2-15/4*v1s-2.5*v1v2+1.25*v2s)+m2**2/r**3*(2*nv1**2-4*nv1*nv2-6*nv2**2-8*v1v2+4*v2s))
        c4v=(m2**2/r**3*(-2*nv1-2*nv2)+m1*m2/r**3*(-63/4*nv1+55/4*nv2)+m2/r**2*(-6*nv1*nv2**2+4.5*nv2**3+nv2*v1s-4*nv1*v1v2+4*nv2*v1v2+4*nv1*v2s-5*nv2*v2s))
        return c2, c4n*n+c4v*v12
    yn=np.array(y); vn=np.array(v); n=(yn[:3]-yn[3:])/7.0
    r1,r2=ref(1.5,5/7,n,vn[:3],vn[3:],7.0)
    print('1PN diff',np.abs(np.array(a1[:3])-r1).max(),' 2PN diff',np.abs(np.array(a2[:3])-r2).max(),' |a2|',np.abs(r2).max())
