"""Unit tests of ibp.py (integration-by-parts reduction and nested one-loop evaluation).
  I1  reduction at two loops vs kite.py (independent implementation: triangle rules and closed formulas), numerators on any line
  I2  nested one-loop evaluation: invariance under unimodular changes of the loop momenta, shifts by p and reordering of the propagators
  I3  nested one-loop evaluation vs kite.py for integrals that factorize or nest at two loops
  I4  three loops: the same integrals (with numerators given as scalar products of line momenta) computed in two different families
      (different loop momenta and different auxiliary forms) agree
Usage: python3 verify_ibp.py"""
import sys, random, itertools, mpmath as mp, sympy as sp
from fractions import Fraction as Fr
import ibp, kite as KT
mp.mp.dps=110; random.seed(11); FAIL=[]
def report(name,err,tol=1e-40):
    ok=bool(err<tol); print(f'{"PASS" if ok else "FAIL"}  {name}   (error {mp.nstr(err,3)})',flush=True)
    if not ok: FAIL.append(name)
d=Fr(37,10); dm=mp.mpf(37)/10; dsp=sp.Rational(37,10)
kref=lambda t: mp.mpf(str(sp.N(sp.sympify(KT.kite(*t)).subs(KT.d,dsp),105)))
# I1
fam2=ibp.Family([(0,1,0),(0,0,1),(-1,1,0),(-1,0,1),(0,1,-1)],2)
tg=[(1,1,1,1,1),(2,1,1,1,1),(1,1,1,1,2),(1,1,1,1,-1),(1,1,1,0,1),(1,0,1,1,1),(1,1,1,1,-2),(1,-1,1,1,1),(1,-1,1,-1,1),(-1,1,1,-1,2),(1,1,0,-2,1),(1,1,1,-1,1),(2,-1,1,2,1),(1,2,-2,1,1),(-2,1,1,1,1)]
r=ibp.reduce(fam2,tg,d,lines=(0,1,2,3,4)); err=0
for t in tg:
    ref=kref(t); err=max(err,abs(r.get(t,mp.mpf(0))-ref)/max(abs(ref),mp.mpf(10)**-50))
report(f'I1  two-loop reduction of {len(tg)} integrals vs kite.py',err,1e-90)
# I2
def unimod(L):
    U=[[int(i==j) for j in range(L)] for i in range(L)]
    for _ in range(8):
        i,j=random.sample(range(L),2); c=random.choice((-1,1)); U[i]=[x+c*y for x,y in zip(U[i],U[j])]
    return U
def transform(v,U,sh):
    L=len(U); return tuple([v[0]+sum(v[1+i]*sh[i] for i in range(L))]+[sum(v[1+i]*U[i][j] for i in range(L)) for j in range(L)])
cases=[[((0,1,0,0),1),((1,1,-1,1),1),((0,0,1,0),1),((0,0,0,1),1)],                                   # four lines in parallel
       [((1,1,0,1),1),((1,0,-1,1),1),((0,1,0,0),1),((0,0,1,0),1),((0,0,0,1),1)],
       [((1,1,0,1),2),((1,0,-1,1),1),((0,1,0,0),1),((1,1,-1,1),1),((0,0,0,1),mp.mpf(3)/2)],
       [((0,1,0,0),1),((-1,1,0,0),1),((0,0,1,0),1),((-1,0,1,0),2),((0,0,0,1),1),((-1,0,0,1),1)]]         # three bubbles in series
err=0
for fs in cases:
    v0=ibp.sp_eval(fs,dm)
    for _ in range(8):
        U=unimod(3); sh=[random.randint(-2,2) for _ in range(3)]; g=[(transform(v,U,sh),a) for v,a in fs]; random.shuffle(g)
        err=max(err,abs(ibp.sp_eval(g,dm)-v0)/abs(v0))
report('I2  nested one-loop evaluation: invariance under changes of loop momenta and reordering',err,1e-90)
# I3
lines2=[(0,1,0),(0,0,1),(-1,1,0),(-1,0,1),(0,1,-1)]; err=0
for t in ((1,1,1,1,0),(2,1,1,3,0),(0,1,1,1,1),(1,0,2,1,1),(1,1,0,1,2),(1,2,1,0,1),(1,1,0,0,1)):
    ref=kref(t); val=ibp.sp_eval([(lines2[j],t[j]) for j in range(5) if t[j]],dm); err=max(err,abs(val-ref)/max(abs(ref),mp.mpf(10)**-50))
report('I3  nested one-loop evaluation vs kite.py (factorized and nested two-loop integrals)',err,1e-90)
# I4: the genuine three-loop graph (lines A-x1, B-x1, x1-x0, A-x2, B-x2, x2-x0, A-x0) in two families
linesA=[(0,1,0,0),(0,0,0,1),(0,1,0,1),(0,0,1,0),(-1,0,0,-1),(-1,0,1,-1),(1,-1,-1,0)]        # k1, q1, k1+q1, k2, q2=-p-q1, k2+q2, k3=p-k1-k2
def family(lines,L=3):
    N=L*(L+1)//2+L; quad=lambda c: [c[u]*c[v]*(1 if u==v else 2) for u in range(L+1) for v in range(u,L+1) if (u,v)!=(0,0)]
    forms=list(lines); norm=lambda v: v if next(x for x in v if x!=0)>0 else tuple(-x for x in v)
    cands=[v for v in itertools.product((-1,0,1),repeat=L+1) if any(v[1:]) and norm(v)==v]; random.shuffle(cands)
    for v in cands:
        if len(forms)==N: break
        if ibp._rank([quad(c) for c in forms+[v]])==len(forms)+1: forms.append(v)
    return ibp.Family(forms,L)
def with_numerator(fam,lines,pows,num):
    """{index vector: coefficient} of prod lines^-pows * prod (q_i.q_j) over the pairs in num"""
    poly={tuple(list(pows)+[0]*(fam.N-len(lines))):Fr(1)}
    for i,j in num:
        w,w0=fam.dot(lines[i],lines[j]); new={}
        for a,c in poly.items():
            if w0!=0: new[a]=new.get(a,0)+c*w0
            for m in range(fam.N):
                if w[m]!=0:
                    b=a[:m]+(a[m]-1,)+a[m+1:]; new[b]=new.get(b,0)+c*w[m]
        poly=new
    return poly
U=unimod(3); sh=[1,0,-1]; linesB=[transform(v,U,sh) for v in linesA]; perm=[3,0,6,2,5,1,4]; linesB=[linesB[i] for i in perm]
famA=family(linesA); famB=family(linesB); err=0
for pows,num in (((1,)*7,[]),((1,)*7,[(0,4)]),((1,)*7,[(0,4),(1,3)]),((1,1,1,1,1,1,1),[(2,5),(0,4),(1,6)]),((1,1,0,1,1,1,1),[(0,5)]),((1,1,1,1,1,0,1),[(1,3),(2,6)])):
    pA=with_numerator(famA,linesA,pows,num); numB=[(perm.index(i),perm.index(j)) for i,j in num]; pB=with_numerator(famB,linesB,[pows[i] for i in perm],numB)
    rA=ibp.reduce(famA,list(pA),d,lines=tuple(range(7))); rB=ibp.reduce(famB,list(pB),d,lines=tuple(range(7)))
    vA=sum(mp.mpf(c.numerator)/mp.mpf(c.denominator)*rA.get(a,mp.mpf(0)) for a,c in pA.items()); vB=sum(mp.mpf(c.numerator)/mp.mpf(c.denominator)*rB.get(a,mp.mpf(0)) for a,c in pB.items())
    err=max(err,abs(vA-vB)/max(abs(vA),mp.mpf(10)**-50))
report('I4  three-loop integrals with numerators: two different families (loop momenta, auxiliary forms) agree',err,1e-80)
print('\nALL UNIT TESTS PASSED' if not FAIL else '\nFAILED: '+', '.join(FAIL)); sys.exit(1 if FAIL else 0)
