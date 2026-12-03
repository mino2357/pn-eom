"""Three-body static part of the 2PN centre of mass: extract f_a and fit N_G(x,y,z)/(xyz)^3."""
import numpy as np, jax, jax.numpy as jnp
from fractions import Fraction
from conserved_2pn_b import build_G
m=[3.,4.,5.]; S,G2,G4,Gstat,check=build_G(3,m); Gs=jax.jit(Gstat)
rng=np.random.default_rng(4)
def two_body(Y):
    out=np.zeros(3)
    for a in range(3):
        for b in range(3):
            if a!=b: out+=m[a]*Y[a]*m[b]*(-5/4*m[a]+7/4*m[b])/np.linalg.norm(Y[a]-Y[b])**2
    return out
data=[]
for _ in range(400):
    Y=rng.normal(size=(3,3))*2+rng.normal(size=3)*3
    g3=(np.asarray(Gs(jnp.asarray(Y.ravel())))-two_body(Y))/(m[0]*m[1]*m[2])
    f=np.linalg.solve(Y.T,g3)
    r=lambda a,b: np.linalg.norm(Y[a]-Y[b])
    for a in range(3):
        b,c=[k for k in range(3) if k!=a]
        data.append((r(a,b),r(a,c),r(b,c),f[a]))
d=np.array(data); x,y,z,f=d.T; s=x+y+z
print('sum rule check: sum_a f_a vs sum_a 1/(r_ab r_ac):', np.abs(f.reshape(-1,3).sum(1)-(1/(x*y)).reshape(-1,3).sum(1)).max())
def fit(p,pz,q):
    deg=2*p+pz+q-2
    basis=[]; seen=set()
    for i in range(deg+1):
        for j in range(deg+1-i):
            k=deg-i-j; key=(min(i,j),max(i,j),k)
            if key in seen: continue
            seen.add(key); basis.append((i,j,k))
    A=np.array([(x**i*y**j*z**k+(x**j*y**i*z**k if i!=j else 0)) for (i,j,k) in basis]).T/(x**p*y**p*z**pz*s**q)[:,None]
    c,res,rk,sv=np.linalg.lstsq(A,f,rcond=None)
    return basis,c,np.abs(A@c-f).max(),sv[0]/sv[-1]
for den in [(1,1,0),(1,2,0),(2,2,0),(2,1,0),(1,1,1),(1,1,2),(2,2,1),(2,2,2),(1,2,2),(2,3,0),(3,3,0),(2,1,2),(1,0,2),(1,0,3)]:
    basis,c,r,cond=fit(*den); print(den,'nbasis',len(basis),'max resid %.2e'%r,'cond %.1e'%cond)
basis,c,r,cond=fit(3,3,0)
import sympy as sp
X,Yv,Z=sp.symbols('x y z',positive=True)
N=0
print('numerator coefficients, f_a = N(x,y,z)/(xyz)^3, x=r_ab,y=r_ac,z=r_bc:')
for (i,j,k),ci in zip(basis,c):
    fr=Fraction(ci).limit_denominator(64); print(f'  x^{i}y^{j}z^{k}(+sym): {ci:+.9f} ~ {fr}  err {abs(ci-float(fr)):.1e}')
    N+=sp.Rational(fr.numerator,fr.denominator)*(X**i*Yv**j*Z**k+(X**j*Yv**i*Z**k if i!=j else 0))
print('N =',sp.factor(N))
print('apart in z:',sp.apart(sp.expand(N/(X*Yv*Z)**3),Z))
