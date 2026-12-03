# Numerical check of the Landau-Lifshitz identity
#   d_mu d_nu H^{a mu b nu} = 2(-g) G^{ab} + (16 pi G/c^4)(-g) t_LL^{ab}
# with H^{a m b n} = gg^{ab} gg^{mn} - gg^{an} gg^{bm},  gg^{ab} = sqrt(-g) g^{ab},
# and (16piG/c^4)(-g)t_LL given by the standard expression in terms of d gg.
import random, itertools
import sympy as sp
random.seed(1)
D=4
d=sp.symbols('d0:4')
def rnd(): return sp.Rational(random.randint(-20,20),100)
eta=sp.diag(-1,1,1,1)
g=sp.zeros(4,4)
for a in range(4):
    for b in range(a,4):
        e=eta[a,b]+rnd()
        for m in range(4): e+=rnd()*d[m]
        for m in range(4):
            for n in range(m,4): e+=rnd()*d[m]*d[n]
        g[a,b]=e; g[b,a]=e
sub0={x:0 for x in d}
def trunc(e,order=2):
    e=sp.expand(e); p=sp.Poly(e,*d)
    return sum((c*sp.prod([d[i]**k for i,k in enumerate(m)]) for m,c in p.terms() if sum(m)<=order),sp.Integer(0))
g0=g.subs(sub0); g0i=g0.inv()
dg=g-g0
gi=g0i - g0i*dg*g0i + g0i*dg*g0i*dg*g0i
gi=gi.applyfunc(trunc)
detg=trunc(g.det())
mdet0=-detg.subs(sub0); x=(-detg-mdet0)/mdet0
sq=sp.sqrt(mdet0)*(1+x/2-x**2/8); sq=trunc(sq)
gg=(sq*gi).applyfunc(trunc)
def D1(f,m): return sp.diff(f,d[m]).subs(sub0)
def D2(f,m,n): return sp.diff(f,d[m],d[n]).subs(sub0)
# LHS
LHS=sp.zeros(4,4)
for a in range(4):
  for b in range(4):
    s=0
    for m in range(4):
      for n in range(4):
        s+=D2(trunc(gg[a,b]*gg[m,n]-gg[a,n]*gg[b,m]),m,n)
    LHS[a,b]=s
# Einstein tensor at 0
Gam=[[[sum(g0i[a,l]*(D1(g[l,b],c)+D1(g[l,c],b)-D1(g[b,c],l)) for l in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
# need dGamma: compute Gamma as function then differentiate (to first order)
gi1=(g0i - g0i*dg*g0i).applyfunc(lambda e: trunc(e,1))
GamF=[[[trunc(sum(gi1[a,l]*(sp.diff(g[l,b],d[c])+sp.diff(g[l,c],d[b])-sp.diff(g[b,c],d[l])) for l in range(4))/2,1) for c in range(4)] for b in range(4)] for a in range(4)]
def Ric(b,c):
    s=0
    for a in range(4):
        s+=D1(GamF[a][b][c],a)-D1(GamF[a][b][a],c)
        for e in range(4):
            s+=Gam[a][a][e]*Gam[e][b][c]-Gam[a][c][e]*Gam[e][b][a]
    return s
R_=sp.Matrix(4,4,lambda b,c:Ric(b,c))
Rs=sum(g0i[a,b]*R_[a,b] for a in range(4) for b in range(4))
Gup=g0i*(R_-Rs*g0/2)*g0i
mg=mdet0
# t_LL expression
dG=[[[D1(gg[a,b],l) for l in range(4)] for b in range(4)] for a in range(4)]  # dG[a][b][l] = d_l gg^{ab}
gl=g0; gu=g0i
T=sp.zeros(4,4)
R4=range(4)
for a in R4:
 for b in R4:
  s=0
  for l in R4:
   for m in R4:
    s+=dG[a][b][l]*dG[l][m][m]-dG[a][l][l]*dG[b][m][m]
  for l in R4:
   for m in R4:
    for n in R4:
     for r in R4:
      s+=sp.Rational(1,2)*gu[a,b]*gl[l,m]*dG[l][n][r]*dG[m][r][n]
      s+=-gu[a,l]*gl[m,n]*dG[b][n][r]*dG[m][r][l]
      s+=-gu[b,l]*gl[m,n]*dG[a][n][r]*dG[m][r][l]
      s+=gl[l,m]*gu[n,r]*dG[a][l][n]*dG[b][m][r]
  for l in R4:
   for m in R4:
    c1=2*gu[a,l]*gu[b,m]-gu[a,b]*gu[l,m]
    if c1==0: continue
    for n in R4:
     for r in R4:
      for s_ in R4:
       for t in R4:
        c2=2*gl[n,r]*gl[s_,t]-gl[r,s_]*gl[n,t]
        if c2==0: continue
        s+=sp.Rational(1,8)*c1*c2*dG[n][t][l]*dG[r][s_][m]
  T[a,b]=s
diff=(LHS-2*mg*Gup-T).applyfunc(lambda e: sp.N(e,30))
print("max |LHS - 2(-g)G - 16piG(-g)t_LL| =", max(abs(e) for e in diff))
print("scale |LHS| =", max(abs(sp.N(e)) for e in LHS))
