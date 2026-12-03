# Independent check: regularized value/gradient at y1 of Poisson integrals vs closed forms.
import sympy as sp, mpmath as mp, random
import pf_bipolar as P
from dalg import *
random.seed(3)
cph,sph,mu=sp.symbols('cph sph mu')
I3=range(3)
num={m1:sp.Rational(2,3),m2:sp.Rational(5,4),G:1}
vals=[sp.Rational(random.randint(-9,9),10) for _ in range(12)]
for k in I3:
    num[v1[k]]=vals[k]; num[v2[k]]=vals[3+k]; num[a1[k]]=vals[6+k]; num[a2[k]]=vals[9+k]
def phiavg(ex):
    ex=sp.expand(ex); P_=sp.Poly(ex,cph,sph); out=0
    for (a,b),c in P_.terms():
        if a%2 or b%2: continue
        out+=c*sp.factorial2(a-1)*sp.factorial2(b-1)/sp.factorial2(a+b)
    return out
def to_bipolar(ex):
    """ex in dalg symbols (frame R=1, n12=z). Return phi-averaged rational fn of r1,r2."""
    s=sp.Symbol('s')
    n1v=(s*cph,s*sph,mu)
    sub={r12:1}
    for k in I3:
        sub[n12[k]]=(0,0,1)[k]; sub[n1[k]]=n1v[k]
        sub[n2[k]]=(r1*n1v[k]+(0,0,1)[k])/r2
    ex=sp.expand(ex.subs(num).subs(sub))
    ex=phiavg(ex)
    ex=sp.expand(ex)
    # even powers of s
    ex=ex.subs(s**2,1-mu**2) if True else ex
    ex=sp.expand(ex).subs(s,sp.sqrt(1-mu**2))
    ex=ex.subs(mu,(r2**2-r1**2-1)/(2*r1))
    return sp.cancel(sp.together(ex.subs({r1:P.r1,r2:P.r2})))
def poisson_at1(src,kind):
    """-(1/4pi) Pf int src K, K=1/r1 (value) or n1_z/r1^2 (z-gradient). returns mpf"""
    K=1/r1 if kind=='val' else n1[2]/r1**2
    f=to_bipolar(src*K)
    v,logs=P.pf(f)
    return -v/(4*mp.pi), logs
def closed_at1(sol,kind):
    ex=sol if kind=='val' else dx(sol,2)
    r_=reg1(ex)
    return sp.N(r_.subs(num).subs(sp.Symbol('R',positive=True),1),30)
# cross piece D12_{ki} = d1k d2i g  solves  Delta = d_k(1/r1) d_i(1/r2)
tests=[]
for (k,i) in [(0,2),(2,2),(0,0),(2,0)]:
    src=dx(1/r1,k)*dx(1/r2,i)
    sol=dy(dy(g12,2,i),1,k)
    tests.append(('D12_%d%d'%(k,i),src,sol))
# self piece of body2: (delta - n2n2)/(4 r2^2) solves d_k(1/r2) d_i(1/r2)
tests.append(('D22_zz',dx(1/r2,2)**2,(1-n2[2]**2)/(4*r2**2)))
# E: (1/r1) d_ij(1/r2) -> d_{2i}d_{2j} g   (non-distributional part only; add delta part separately)
for kind in ['val','grad']:
    for name,src,sol in tests:
        pv,logs=poisson_at1(src,kind); cv=closed_at1(sol,kind)
        print(kind,name,'Poisson-Pf =',mp.nstr(pv,20),' closed =',cv,' logs',logs,flush=True)
