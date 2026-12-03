"""Unit tests of the automatic engine auto.py against independent numerical evaluations (numpy; no code shared with auto.py).
  U1  field vertices of order n = 2..5 (Engine.ML) vs the exact action density: (eta + h)^-1 formed numerically, the n-th order term extracted by a
      Cauchy integral in h -> lambda h, the multilinear part by inclusion-exclusion over subsets of the fields
  U2  world-line vertices of order n = 1..4 (Engine.MLP) vs -sqrt(-g_00) with g_mn = det(1 + h eta)^cd (eta + h)^-1, same extraction
  U3  field equation: the first-order field generated from the world-line vertex by Engine.from_source equals h_1 = -4 m u T T
Usage: python3 verify_auto.py"""
import sys, itertools, numpy as np, sympy as sp
from sympy import QQ
import auto
rng=np.random.default_rng(2024); FAIL=[]
def report(name,err,tol=1e-9):
    ok=bool(err<tol); print(f'{"PASS" if ok else "FAIL"}  {name}   (error {err:.1e})',flush=True)
    if not ok: FAIL.append(name)
NS=4; nb=3; E=auto.Engine(nb); eta=np.diag([-1.0]+[1.0]*NS); cdv=0.37
mvec={'m%d'%i:rng.normal(size=NS) for i in range(nb)}
val={}
for nm in E.names:
    if nm in ('cd',): val[nm]=cdv
    elif nm=='dd': val[nm]=float(NS)
    elif nm=='pi': val[nm]=np.pi
    elif nm.startswith('I'): val[nm]=rng.uniform(0.5,1.5)
    elif '.' in nm and 'e' not in nm:
        a,b=nm.split('.'); val[nm]=float(mvec[a]@mvec[b])
    else: val[nm]=0.0
def num(ex):
    tot=0.0
    for mon,cf in ex.terms(): tot+=float(cf.numerator)/float(cf.denominator)*np.prod([val[E.names[j]]**e for j,e in enumerate(mon) if e])
    return tot
q=lambda: QQ(int(rng.choice([-9,-7,-5,-4,-3,-2,-1,1,2,3,4,5,7,9])),int(rng.integers(5,12)))        # nonzero
def rvec(nsp): return auto.Vec(E.R.ground_new(q()),{'m%d'%i:E.R.ground_new(q()) for i in rng.choice(nb,size=nsp,replace=False)})
def rfield(nterms=2,nsp=2,with_eta=True):
    """random field: nterms outer products of vectors with nsp spatial components each, plus a multiple of eta"""
    kap=tuple(int(x) for x in rng.integers(-2,3,size=nb))
    return auto.Field([(E.R.ground_new(q()),rvec(nsp),rvec(nsp)) for _ in range(nterms)],E.R.ground_new(q())*E.half if with_eta else E.zero,kap,{},[],0,(0,0))
SIZE={1:(2,2,True),2:(2,2,True),3:(2,2,True),4:(1,1,True),5:(1,1,False)}       # smaller random fields at high order (the algebra grows fast)
def nvec(X): return np.concatenate([[num(X.t)],sum((num(c)*mvec[n] for n,c in X.s.items()),np.zeros(NS))])
def ntens(f):
    h=num(f.eta)*np.linalg.inv(eta)
    for c,X,Y in f.terms:
        x,y=nvec(X),nvec(Y); h=h+num(c)*(np.outer(x,y)+np.outer(y,x))/2
    kap=np.concatenate([[0.0],sum((k*mvec['m%d'%i] for i,k in enumerate(f.kap)),np.zeros(NS))])
    return h,np.einsum('r,ab->rab',kap,h)
def density(h,dh):
    Gu=np.linalg.inv(eta)+h; N=np.linalg.inv(Gu)
    C=np.einsum('am,bn->abmn',N,N)-cdv*np.einsum('ab,mn->abmn',N,N)
    return -0.5*np.einsum('abmn,rs,rab,smn->',C,Gu,dh,dh)+np.einsum('ab,man,nbm->',N,dh,dh)-np.einsum('ab,mam,nbn->',N,dh,dh)
def matter(h,dh):
    Gu=np.linalg.inv(eta)+h; N=np.linalg.inv(Gu); det=np.linalg.det(np.eye(NS+1)+h@eta)
    return -np.sqrt(-N[0,0]*det**cdv+0j)
def multilinear(fun,tens,n):
    """coefficient of eps_1 ... eps_n of fun(sum eps_i h_i): n-dimensional Cauchy integral over the torus |eps_i| = rho (no cancellation between
       large terms).  The fields are scaled to unit spectral norm, so |sum eps_i h_i| <= n rho = 0.3; the aliasing error is of relative order rho^NF."""
    NF={1:32,2:32,3:16,4:10,5:8}[n]; sc=[1.0/np.linalg.norm(t[0],2) for t in tens]; rho=0.3/n
    th=rho*np.exp(2j*np.pi*np.arange(NF)/NF); grid=np.zeros((NF,)*n,dtype=complex)
    for ix in itertools.product(range(NF),repeat=n):
        h=sum(th[i]*sc[k]*tens[k][0] for k,i in enumerate(ix)); dh=sum(th[i]*sc[k]*tens[k][1] for k,i in enumerate(ix)); grid[ix]=fun(h,dh)
    return np.fft.fftn(grid)[(1,)*n]/NF**n/rho**n/np.prod(sc)
for n in (2,3,4,5):
    fs=[rfield(*SIZE[n]) for _ in range(n)]; tens=[ntens(f) for f in fs]
    ref=-multilinear(density,tens,n); got=num(E.ML(fs))                # two derivatives: (i)^2 = -1
    report(f'U1  field vertex of order {n} vs the exact action density',abs(got-ref)/abs(ref),1e-7)
for n in (1,2,3,4):
    fs=[rfield(*SIZE[n]) for _ in range(n)]; tens=[ntens(f) for f in fs]
    ref=multilinear(matter,tens,n); got=num(E.MLP(fs)); report(f'U2  world-line vertex of order {n} vs -sqrt(-g_00)',abs(got-ref)/abs(ref),1e-7)
val['cd']=1.0/(NS-1)                                                   # the field equation uses cd = 1/(d-1)
f1=E.from_source(32*E.g['pi']*E.MLP([E.test(None)]),E.prop([0]),E.unit(0),{0:'a'},[],1,(1,0)); h1=E.h1('a',0)
report('U3  first-order field from the field equation equals h_1 = -4 m u T T',np.abs(ntens(f1)[0]-ntens(h1)[0]).max()/np.abs(ntens(h1)[0]).max(),1e-13)
print('\nALL UNIT TESTS PASSED' if not FAIL else '\nFAILED: '+', '.join(FAIL)); sys.exit(1 if FAIL else 0)
