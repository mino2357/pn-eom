"""Order-reduced acceleration at O(G) and O(G^2) through 3PN from the Lagrangian sectors
   L0 (free), L1 (pm1.py, O(G)), L2 (g2d.py, O(G^2), finite part), compared with Blanchet, Living Rev. Relativ. (arXiv:1310.1528v6) eq. (339).
With  a = G a1 + G^2 a2 + ...  and the generalized Euler-Lagrange expression E = E0 + G E1 + G^2 E2,  E0 = -M(v) a:
   a1 = M^-1 E1(y,v,0,...),      a2 = M^-1 [ dE1/dJ . (0,0,a1,D a1,D^2 a1,...) + E2(y,v,0,...) ],   D = v.d/dy  (free motion).
The pole part of L2 multiplies jets of order >= 2 and contributes only from O(G^3).
The dependence on x = 1/c^2 is extracted by a polynomial fit."""
import sys, pickle, numpy as np, sympy as sp, jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
import g2, pm1
from g2_check import ELgen, highest
import g2_pair_data as data
def lam2(expr,K):
    d=[g2.A[0][i]-g2.B[0][i] for i in range(3)]
    ex=expr.subs(g2.Dn,sp.sqrt(sum(g2.dvec[i]**2 for i in range(3)))).subs({g2.dvec[i]:d[i] for i in range(3)})
    args=[[g2.A[n][i] for n in range(K+1) for i in range(3)],[g2.B[n][i] for n in range(K+1) for i in range(3)]]
    f=sp.lambdify(args,ex,modules='jax',cse=True)
    return lambda Ja,Jb: f(Ja[:K+1].reshape(-1),Jb[:K+1].reshape(-1))
# ---------------- reference: eq. (339), terms of order G and G^2 (accelerations of both bodies)
def ref(y,v,m,order):
    """returns (a_G1, a_G2), arrays (2,3): coefficients of G and G^2 at c^-order"""
    out1=np.zeros((2,3)); out2=np.zeros((2,3))
    for a,b in ((0,1),(1,0)):
        d=y[a]-y[b]; r=np.linalg.norm(d); n=d/r; v1,v2=v[a],v[b]; v12=v1-v2
        n1=n@v1; n2=n@v2; s11=v1@v1; s22=v2@v2; s12=v1@v2; m1,m2=m[a],m[b]
        if order==0: N1=-1.0; V1=0; Na=Nb=Va=Vb=0
        if order==2:
            N1=1.5*n2**2-s11+4*s12-2*s22; V1=4*n1-3*n2; Na=5.0; Nb=4.0; Va=Vb=0      # Na: G^2 m1 m2/r^3, Nb: G^2 m2^2/r^3 (direction n)
        if order==4:
            N1=-15/8*n2**4+1.5*n2**2*s11-6*n2**2*s12-2*s12**2+4.5*n2**2*s22+4*s12*s22-2*s22**2
            Na=39/2*n1**2-39*n1*n2+17/2*n2**2-15/4*s11-5/2*s12+5/4*s22
            Nb=2*n1**2-4*n1*n2-6*n2**2-8*s12+4*s22
            Vb=-2*n1-2*n2; Va=-63/4*n1+55/4*n2
            V1=-6*n1*n2**2+4.5*n2**3+n2*s11-4*n1*s12+4*n2*s12+4*n1*s22-5*n2*s22
        if order==6:
            N1=(35/16*n2**6-15/8*n2**4*s11+15/2*n2**4*s12+3*n2**2*s12**2-15/2*n2**4*s22+1.5*n2**2*s11*s22-12*n2**2*s12*s22
                -2*s12**2*s22+15/2*n2**2*s22**2+4*s12*s22**2-2*s22**3)
            Na=(-171/8*n1**4+171/2*n1**3*n2-723/4*n1**2*n2**2+383/2*n1*n2**3-455/8*n2**4+229/4*n1**2*s11-205/2*n1*n2*s11
                +191/4*n2**2*s11-91/8*s11**2-229/2*n1**2*s12+244*n1*n2*s12-225/2*n2**2*s12+91/2*s11*s12-177/4*s12**2
                +229/4*n1**2*s22-283/2*n1*n2*s22+259/4*n2**2*s22-91/4*s11*s22+43*s12*s22-81/8*s22**2)
            Nb=(-6*n1**2*n2**2+12*n1*n2**3+6*n2**4+4*n1*n2*s12+12*n2**2*s12+4*s12**2-4*n1*n2*s22-12*n2**2*s22-8*s12*s22+4*s22**2)
            V1=(15/2*n1*n2**4-45/8*n2**5-1.5*n2**3*s11+6*n1*n2**2*s12-6*n2**3*s12-2*n2*s12**2-12*n1*n2**2*s22+12*n2**3*s22
                +n2*s11*s22-4*n1*s12*s22+8*n2*s12*s22+4*n1*s22**2-7*n2*s22**2)
            Vb=-2*n1**2*n2+8*n1*n2**2+2*n2**3+2*n1*s12+4*n2*s12-2*n1*s22-4*n2*s22
            Va=(-243/4*n1**3+565/4*n1**2*n2-269/4*n1*n2**2-95/12*n2**3+207/8*n1*s11-137/8*n2*s11-36*n1*s12+27/4*n2*s12+81/8*n1*s22+83/8*n2*s22)
        out1[a]=m2/r**2*(N1*n+V1*v12)
        out2[a]=(m1*m2*Na+m2**2*Nb)/r**3*n+(m1*m2*Va+m2**2*Vb)/r**3*v12
    return out1,out2
if __name__=='__main__':
    m=np.array([1.3,0.7]); mj=jnp.asarray(m); rng=np.random.default_rng(7)
    y0=rng.normal(size=6); v0=rng.normal(size=6)*0.35
    mm=jnp.repeat(mj,3)
    L1n=[lam2(pm1.L1PM(n),3) for n in range(4)]
    fin={k:sp.sympify(s,locals={'D':g2.Dn}) for k,s in data.FINITE.items()}
    K2={k:highest(fin[k]) for k in fin}; L2n={k:lam2(fin[k],K2[k]) for k in fin}
    def L0(J,x):
        v2=jnp.stack([jnp.sum(J[1,:3]**2),jnp.sum(J[1,3:]**2)])
        return jnp.sum(mj*(v2/2+x*v2**2/8+x**2*v2**3/16+5*x**3*v2**4/128))
    def L1(J,x): return mj[0]*mj[1]*sum(x**n*L1n[n](J[:,:3],J[:,3:]) for n in range(4))
    T=9
    def jets(y,v,rows=()):
        J=jnp.zeros((T,6)); J=J.at[0].set(y).at[1].set(v)
        for i,r in enumerate(rows): J=J.at[2+i].set(r)
        return J
    def a1_fun(y,v,x):
        M=jax.hessian(lambda vv: L0(jets(y,vv),x))(v)
        return jnp.linalg.solve(M,ELgen(lambda J: L1(J,x),3)(jets(y,v)))
    def free_derivs(y,v,x,nmax):          # d^n/dtau^n a1(y + v tau, v)
        f=lambda tau: a1_fun(y+v*tau,v,x); out=[f(0.0)]; g=f
        for _ in range(nmax):
            g=(lambda g_: lambda tau: jax.jvp(g_,(tau,),(1.0,))[1])(g); out.append(g(0.0))
        return out
    def a12(y,v,x):
        M=jax.hessian(lambda vv: L0(jets(y,vv),x))(v)
        rows=free_derivs(y,v,x,4)
        E1=ELgen(lambda J: L1(J,x),3)
        dE1=jax.jvp(E1,(jets(y,v),),(jets(0*y,0*v,rows),))[1]
        return rows[0],M,dE1
    y=jnp.asarray(y0); v=jnp.asarray(v0)
    print('computing E2_n ...',flush=True)
    E2={}
    for k in sorted(L2n):
        Lk=(lambda k: lambda J: mj[0]**2*mj[1]*L2n[k](J[:,:3],J[:,3:])+mj[1]**2*mj[0]*L2n[k](J[:,3:],J[:,:3]))(k)
        E2[k]=np.asarray(ELgen(Lk,K2[k])(jets(y,v))); print('  E2 at eps^%d done'%k,flush=True)
    deg=12; xs=np.cos(np.pi*(np.arange(21)+0.5)/21)
    a12j=jax.jit(a12)
    A1=[]; A2=[]
    for ix,x in enumerate(xs):
        a1,M,dE1=a12j(y,v,float(x))
        if ix==0: print('  first node done (compiled)',flush=True)
        rhs=np.asarray(dE1)+sum(x**(k//2)*E2[k] for k in E2)
        A1.append(np.asarray(a1)); A2.append(np.linalg.solve(np.asarray(M),rhs))
    c1=np.polynomial.polynomial.polyfit(xs,np.array(A1),deg); c2=np.polynomial.polynomial.polyfit(xs,np.array(A2),deg)
    Y=y0.reshape(2,3); V=v0.reshape(2,3)
    for order in (0,2,4,6):
        r1,r2=ref(Y,V,m,order); n=order//2
        print(f'c^-{order}:  O(G):  max |a - (339)| = {np.abs(c1[n]-r1.ravel()).max():.1e} (scale {np.abs(r1).max():.1e})'
              +(f'    O(G^2): max |a - (339)| = {np.abs(c2[n]-r2.ravel()).max():.1e} (scale {np.abs(r2).max():.1e})' if order else ''),flush=True)
