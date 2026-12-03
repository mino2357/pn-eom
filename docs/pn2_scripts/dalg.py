# Differential algebra for two point-particle fields.
import sympy as sp
from functools import lru_cache
r1,r2,r12=sp.symbols('r1 r2 r12',positive=True)
def vec(n): return sp.symbols(n+'x '+n+'y '+n+'z')
n1=vec('n1'); n2=vec('n2'); n12=vec('n12')
v1=vec('v1'); v2=vec('v2'); a1=vec('a1'); a2=vec('a2'); b1=vec('b1'); b2=vec('b2'); c1=vec('c1'); c2=vec('c2')
G,m1,m2,e=sp.symbols('G m1 m2 epsilon',positive=True)
dl=lambda i,j: 1 if i==j else 0
dot=lambda A,B: sum(A[i]*B[i] for i in range(3))
# derivative rules: rule[var][sym] -> expression ; var in ('x',k),('y1',k),('y2',k)
rule={}
for k in range(3):
    rx={r1:n1[k], r2:n2[k]}
    ry1={r1:-n1[k], r12:n12[k]}
    ry2={r2:-n2[k], r12:-n12[k]}
    for j in range(3):
        rx[n1[j]]=(dl(j,k)-n1[j]*n1[k])/r1
        rx[n2[j]]=(dl(j,k)-n2[j]*n2[k])/r2
        ry1[n1[j]]=-(dl(j,k)-n1[j]*n1[k])/r1
        ry1[n12[j]]=(dl(j,k)-n12[j]*n12[k])/r12
        ry2[n2[j]]=-(dl(j,k)-n2[j]*n2[k])/r2
        ry2[n12[j]]=-(dl(j,k)-n12[j]*n12[k])/r12
    rule[('x',k)]=rx; rule[('y1',k)]=ry1; rule[('y2',k)]=ry2
def d(ex,var):
    r=rule[var]; out=0
    for s in ex.free_symbols:
        if s in r: out+=sp.diff(ex,s)*r[s]
    return out
def dx(ex,k): return d(ex,('x',k))
def dy(ex,a,k): return d(ex,('y%d'%a,k))
chain={}
for k in range(3):
    chain[v1[k]]=a1[k]; chain[v2[k]]=a2[k]; chain[a1[k]]=b1[k]; chain[a2[k]]=b2[k]; chain[b1[k]]=c1[k]; chain[b2[k]]=c2[k]
def Dt(ex):
    """partial d/dt at fixed field point x"""
    out=0
    for k in range(3):
        out+=v1[k]*dy(ex,1,k)+v2[k]*dy(ex,2,k)
    for s in ex.free_symbols:
        if s in chain: out+=sp.diff(ex,s)*chain[s]
    return out
g12=sp.log(r1+r2+r12)
# ---------- Hadamard regularization at y1 ------------
r,R=sp.symbols('r R',positive=True)
nx,ny,nz=sp.symbols('nx ny nz')
nn=(nx,ny,nz)
def _sphavg(poly):
    poly=sp.expand(poly)
    P=sp.Poly(poly,nx,ny,nz); out=0
    from sympy import factorial2
    for (i,j,k),c in P.terms():
        if i%2 or j%2 or k%2: continue
        out+=c*sp.factorial2(i-1)*sp.factorial2(j-1)*sp.factorial2(k-1)/sp.factorial2(i+j+k+1)
    return out
def reg1(ex,order=None):
    """Hadamard regularized value at y1 in frame y1=0,y2=(0,0,-R): n12=(0,0,1), r12=R."""
    R2=sp.sqrt(R**2+2*R*r*nz+r**2)
    sub={r1:r,r12:R,r2:R2}
    for k in range(3):
        sub[n1[k]]=nn[k]; sub[n12[k]]=(0,0,1)[k]
        sub[n2[k]]=(r*nn[k]+R*(0,0,1)[k])/R2
    f=ex.subs(sub)
    # Laurent expansion in r up to r^0
    s=sp.series(f,r,0,1).removeO()
    s=sp.expand(s)
    f0=s.coeff(r,0) if s.has(r) else s
    # f0 may still contain r with zero power? collect properly
    terms=sp.Add.make_args(s); f0=0
    for t_ in terms:
        c,p=t_.as_coeff_exponent(r)
        if p==0: f0+=t_
    return sp.simplify(_sphavg(f0)) if f0!=0 else sp.Integer(0)
FR={r12:R}
for k in range(3): FR[n12[k]]=(0,0,1)[k]
def frame(ex): return ex.subs(FR)
