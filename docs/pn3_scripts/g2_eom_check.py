"""Check of the O(G) and O(G^2) sectors through 3PN against Blanchet, Living Rev. Relativ. (arXiv:1310.1528v6) eq. (339):
the accelerations of eq. (339) are substituted into the generalized Euler-Lagrange expression E = E0 + G E1 + G^2 E2 of
   L0 (free), L1 (pm1.py, O(G)), L2 (g2d.py, O(G^2), finite part),
and E must vanish order by order in G and x = 1/c^2.  With a_ref = G a1 + G^2 a2, a_k = sum_m x^m a_{k,m}, and E0 = -M(v) a,
M = sum_j x^j M_j, E_k = sum_n x^n E_{k,n} (linear in the Lagrangian):
   O(G   x^N):  E_{1,N}(y,v,0,...)                                         = sum_{j+m=N} M_j a_{1,m}
   O(G^2 x^N):  sum_{n+m=N} dE_{1,n}/dJ . (0,0,a_{1,m},D a_{1,m},...) + E_{2,N}(y,v,0,...) = sum_{j+m=N} M_j a_{2,m}
(D = v.d/dy: the higher jets of the O(G) solution; the pole part of L2 multiplies jets of order >= 2 and enters only at O(G^3)).
Usage: python3 g2_eom_check.py [cache.npz]"""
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
def ref(y,v,m,order,xp=np):
    """returns (a_G1, a_G2), flattened (6,): coefficients of G and G^2 at c^-order of eq. (339); y, v of shape (2,3)"""
    out1=[None,None]; out2=[None,None]
    for a,b in ((0,1),(1,0)):
        d=y[a]-y[b]; r=xp.sqrt(d@d); n=d/r; v1,v2=v[a],v[b]; v12=v1-v2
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
    return xp.concatenate(out1),xp.concatenate(out2)
if __name__=='__main__':
    m=np.array([1.3,0.7]); mj=jnp.asarray(m); rng=np.random.default_rng(7)
    y0=rng.normal(size=6); v0=rng.normal(size=6)*0.35
    mm=jnp.repeat(mj,3)
    L1n=[lam2(pm1.L1PM(n),3) for n in range(4)]
    import os, time
    T=9
    def jets(y,v,rows=()):
        J=jnp.zeros((T,6)); J=J.at[0].set(y).at[1].set(v)
        for i,r in enumerate(rows): J=J.at[2+i].set(r)
        return J
    y=jnp.asarray(y0); v=jnp.asarray(v0); J0=jets(y,v)
    # mass matrix M = sum_j x^j M_j
    L0j=[lambda vv: jnp.sum(mm*vv**2)/2]+[(lambda k,c: lambda vv: jnp.sum(mj*c*jnp.stack([jnp.sum(vv[:3]**2),jnp.sum(vv[3:]**2)])**k))(k,c) for k,c in ((2,1/8),(3,1/16),(4,5/128))]
    Mj=[np.asarray(jax.hessian(f)(v)) for f in L0j]
    # reference accelerations and the free-motion jets of the O(G) part
    a1r=[(lambda o: lambda yy,vv: ref(yy.reshape(2,3),vv.reshape(2,3),mj,o,jnp)[0])(o) for o in (0,2,4,6)]
    a2r=[np.zeros(6)]+[np.asarray(ref(y.reshape(2,3),v.reshape(2,3),mj,o,jnp)[1]) for o in (2,4,6)]
    def free_jets(f):
        g=lambda tau: f(y+v*tau,v); out=[g(0.0)]
        for _ in range(4):
            g=(lambda g_: lambda tau: jax.jvp(g_,(tau,),(1.0,))[1])(g); out.append(g(0.0))
        return jets(0*y,0*v,out)
    W=[free_jets(f) for f in a1r]; a1v=[np.asarray(w[2]) for w in W]
    # O(G) Euler-Lagrange expressions and their linear response to the jets
    t0=time.time(); E1=[]; dE1={}
    for n in range(4):
        En=ELgen((lambda n: lambda J: mj[0]*mj[1]*L1n[n](J[:,:3],J[:,3:]))(n),3)
        F=lambda J,Wd: jax.jvp(En,(J,),(Wd,))        # only a few evaluations are needed: no compilation
        for m_ in range(4-n):
            val,tan=F(J0,W[m_]); dE1[(n,m_)]=np.asarray(tan)
        E1.append(np.asarray(val)); print('  E1 and its response at x^%d done %.0fs'%(n,time.time()-t0),flush=True)
    cache=sys.argv[1] if len(sys.argv)>1 else None
    if cache and os.path.exists(cache):
        z=np.load(cache); E2={int(k):z[k] for k in z.files}
    else:
        fin={k:sp.sympify(s_,locals={'D':g2.Dn}) for k,s_ in data.FINITE.items()}; E2={}
        for k in sorted(fin):
            K=highest(fin[k]); P=lam2(fin[k],K)
            E2[k]=np.asarray(ELgen(lambda J: mj[0]**2*mj[1]*P(J[:,:3],J[:,3:])+mj[1]**2*mj[0]*P(J[:,3:],J[:,:3]),K)(J0)); print('  E2 at eps^%d done'%k,flush=True)
        if cache: np.savez(cache,**{str(k):val for k,val in E2.items()})
    # logarithmic part of L2:  -2 POLE ln D.  (POLE/ep itself is a total derivative plus terms quadratic in the accelerations,
    # so it does not contribute at O(G^2); the logarithm multiplies terms linear in the accelerations, which do.)
    pole=sp.sympify(data.POLE[6],locals={'D':g2.Dn}); Plog=lam2(-2*pole*sp.log(g2.Dn),highest(pole))
    Elog=np.asarray(ELgen(lambda J: mj[0]**2*mj[1]*Plog(J[:,:3],J[:,3:])+mj[1]**2*mj[0]*Plog(J[:,3:],J[:,:3]),highest(pole))(J0))
    Epole=np.asarray(ELgen((lambda Pp: lambda J: mj[0]**2*mj[1]*Pp(J[:,:3],J[:,3:])+mj[1]**2*mj[0]*Pp(J[:,3:],J[:,:3]))(lam2(pole,highest(pole))),highest(pole))(J0))
    print('  Euler-Lagrange expression of the pole part alone at zero accelerations: %.1e;  of the logarithmic part: %.1e'%(np.abs(Epole).max(),np.abs(Elog).max()),flush=True)
    E2={k:val.copy() for k,val in E2.items()}; E2[6]=E2[6]+Elog
    for N in range(4):
        r1=E1[N]-sum(Mj[j]@a1v[N-j] for j in range(N+1))
        line=f'c^-{2*N}:  O(G) residual {np.abs(r1).max():.1e} (scale {np.abs(E1[N]).max():.1e})'
        if N:
            lhs=sum(dE1[(n,N-n)] for n in range(N+1))+E2[2*N]; r2=lhs-sum(Mj[j]@a2r[N-j] for j in range(N+1))
            line+=f'     O(G^2) residual {np.abs(r2).max():.1e} (scale {np.abs(Mj[0]@a2r[N]).max():.1e})'
        print(line,flush=True)
