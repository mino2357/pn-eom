"""Check of tri3pt.py: convergent third and fourth derivatives of the closed forms against 3D quadrature
(docs/pn2_scripts/fokker/kint.py).   Usage: python3 tri3pt_check.py out.pkl   (about 5 minutes)"""
import sys, pickle, numpy as np, sympy as sp
import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../pn2_scripts/fokker'))
from kint import integrate
d=pickle.load(open(sys.argv[1],'rb'))
Y=sp.symbols('ya0:3'); Yb=sp.symbols('yb0:3'); Yc=sp.symbols('yc0:3')
dist=lambda P,Q: sp.sqrt(sum((p-q)**2 for p,q in zip(P,Q)))
xs,ys,zs=sp.symbols('x y z',positive=True); L=sp.Symbol('L')
sub={xs:dist(Yb,Yc),ys:dist(Y,Yb),zs:dist(Y,Yc)}
def T(U): return -4*sp.pi*U.subs(L,sp.log(xs+ys+zs)).subs(sub)
ya=np.array([0.3,-0.2,0.1]); yb=np.array([-1.1,0.4,0.7]); yc=np.array([0.9,1.3,-0.5])
num={**dict(zip(Y,ya)),**dict(zip(Yb,yb)),**dict(zip(Yc,yc))}
def nv(x,p):
    dd=x-p; r=np.linalg.norm(dd,axis=-1); return r,dd/r[...,None]
tests=[]
# 1) d_{a j} d_{b i} d_{c i} T(1,-1,-1) = int (d_{a j} r_a)(d_{b i} 1/r_b)(d_{c i} 1/r_c),  d_{y_a} r_a = -n_a,  d_{y_b} 1/r_b = n_b/r_b^2
j=0
ex=sp.diff(T(d['U1']),Y[j],*[]) ; ex=sum(sp.diff(T(d['U1']),Y[j],Yb[i],Yc[i]) for i in range(3))
def F1(x):
    ra,na=nv(x,ya); rb,nb=nv(x,yb); rc,nc=nv(x,yc)
    return (-na[...,j])*np.sum(nb*nc,axis=-1)/(rb**2*rc**2)
tests.append(('d_a0 d_b.d_c T(1,-1,-1)',ex,F1))
# 2) d_{a0}^3 ... for T(3,-1,-1): d_{a i}d_{a i} r_a^3 = 12 r_a ; use d_{a0} d_{b i} d_{c i} d_{a k} d_{a k} T(3,-1,-1) = 12 * test1 (trivial); instead d_{a0} d_{a1} d_{b i} d_{c i} T(3,-1,-1)
ex2=sum(sp.diff(T(d['U3']),Y[0],Y[1],Yb[i],Yc[i]) for i in range(3))
def F2(x):
    ra,na=nv(x,ya); rb,nb=nv(x,yb); rc,nc=nv(x,yc)
    # d_{a0} d_{a1} r_a^3 = 3 r_a (delta_01 + n0 n1) = 3 r_a n0 n1
    return 3*ra*na[...,0]*na[...,1]*np.sum(nb*nc,axis=-1)/(rb**2*rc**2)
tests.append(('d_a0 d_a1 d_b.d_c T(3,-1,-1)',ex2,F2))
# 3) T(1,1,-1): d_{a0} d_{b1} d_{c i} d_{c i} ... Delta_c 1/r_c is a delta; use d_{a0} d_{b0} d_{c0} d_{c1}
ex3=sp.diff(T(d['U11']),Y[0],Yb[0],Yc[0],Yc[1])
def F3(x):
    ra,na=nv(x,ya); rb,nb=nv(x,yb); rc,nc=nv(x,yc)
    # d_{c0}d_{c1} 1/r_c = (3 n0 n1 - delta)/r_c^3 with x - y_c sign: d_y = -d_x, two derivatives -> same sign
    return (-na[...,0])*(-nb[...,0])*(3*nc[...,0]*nc[...,1])/rc**3
tests.append(('d_a0 d_b0 d_c0 d_c1 T(1,1,-1)',ex3,F3))
for name,ex,F in tests:
    cl=float(ex.subs(num).evalf(20))
    q1=integrate(F,[ya,yb,yc],nr=60,nth=40,nph=80); q2=integrate(F,[ya,yb,yc],nr=90,nth=60,nph=120)
    print(f'{name}: closed form {cl:.12f}  quadrature {q1:.12f} / {q2:.12f}')
