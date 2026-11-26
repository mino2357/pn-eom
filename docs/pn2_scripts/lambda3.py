import sympy as sp, pickle, time, itertools
e=sp.symbols('epsilon')
T0=time.time()
crd='txyz'
base=['V','Vx','Vy','Vz','Wxx','Wxy','Wxz','Wyy','Wyz','Wzz','Rx','Ry','Rz','H6']
J={}
def sym(n,ders=''):
    ders=''.join(sorted(ders,key=crd.index))
    key=n+('_'+ders if ders else '')
    if key not in J: J[key]=sp.Symbol(key)
    return J[key]
jet={}
for n in base:
    jet[sym(n)]=(n,'')
    for a in crd:
        jet[sym(n,a)]=(n,a)
        for b in crd: jet[sym(n,a+b)]=(n,''.join(sorted(a+b,key=crd.index)))
def dsym(s,m):
    n,d=jet[s]; return sym(n,d+crd[m])
def D(ex,m):   # coordinate derivative d_m (m=0 is d/dx^0 = e d/dt)
    ex=sp.expand(ex); r=0
    for s in ex.free_symbols:
        if s in jet:
            r+=sp.diff(ex,s)*dsym(s,m)
    return sp.expand(r*(e if m==0 else 1))
def tr(ex,n=6):
    ex=sp.expand(ex); return sum(ex.coeff(e,k)*e**k for k in range(0,n+1))
V=sym('V'); Vi=[sym('Vx'),sym('Vy'),sym('Vz')]; Ri=[sym('Rx'),sym('Ry'),sym('Rz')]; H6=sym('H6')
def W(i,j): return sym('W'+''.join(sorted('xyz'[i]+'xyz'[j])))
Wtr=W(0,0)+W(1,1)+W(2,2)
h=sp.zeros(4,4)
hij=[[-4*e**4*(W(i,j)-sp.Rational(1,2)*(1 if i==j else 0)*Wtr) for j in range(3)] for i in range(3)]
trh=sum(hij[i][i] for i in range(3))
h[0,0]=sp.expand(-4*e**2*V-8*e**4*V**2+e**6*H6-trh)
for i in range(3):
    h[0,i+1]=h[i+1,0]=-4*e**3*Vi[i]-8*e**5*(Ri[i]+V*Vi[i])
    for j in range(3): h[i+1,j+1]=hij[i][j]
eta=sp.diag(-1,1,1,1); gg=eta+h
mg=tr(-gg.det()); u=mg-1
isq=tr(1-u/2+3*u**2/8-5*u**3/16)
gu=(gg*isq).applyfunc(tr)
dd=(gu-eta).applyfunc(tr)
gd=eta.copy(); term=eta.copy()
for k in range(1,4):
    term=(-term*dd*eta).applyfunc(tr); gd=(gd+term).applyfunc(tr)
print('metric',time.time()-T0,flush=True)
R4=range(4)
dh=[[[D(h[a,b],m) for m in R4] for b in R4] for a in R4]
def Lam(a,b,n):
    trn=lambda ex: tr(ex,n)
    s=0
    for m in R4:
        for nn in R4:
            if h[m,nn]!=0: s+=-h[m,nn]*D(dh[a][b][m],nn)
            s+=dh[a][nn][m]*dh[b][m][nn]
    for m in R4:
     for nn in R4:
      for l in R4:
       for tt in R4:
        s+=sp.Rational(1,2)*gu[a,b]*gd[m,nn]*dh[m][tt][l]*dh[nn][l][tt]
        s+=-gu[a,m]*gd[nn,tt]*dh[b][tt][l]*dh[nn][l][m]
        s+=-gu[b,m]*gd[nn,tt]*dh[a][tt][l]*dh[nn][l][m]
        s+=gd[m,nn]*gu[l,tt]*dh[a][m][l]*dh[b][nn][tt]
     s=trn(s)
    for m in R4:
     for nn in R4:
      c1=trn(2*gu[a,m]*gu[b,nn]-gu[a,b]*gu[m,nn])
      if c1==0: continue
      for l in R4:
       for tt in R4:
        for ee in R4:
         for p in R4:
          c2=2*gd[l,tt]*gd[ee,p]-gd[tt,ee]*gd[l,p]
          if c2==0: continue
          s+=sp.Rational(1,8)*c1*c2*dh[l][p][m]*dh[tt][ee][nn]
      s=trn(s)
    return trn(s)
L00=Lam(0,0,6); print('L00',time.time()-T0,flush=True)
Lii=sum(Lam(i,i,6) for i in (1,2,3)); print('Lii',time.time()-T0,flush=True)
L0i=[Lam(0,i,5) for i in (1,2,3)]; print('L0i',time.time()-T0,flush=True)
Lij={(i,j):Lam(i,j,4) for i in (1,2,3) for j in (1,2,3) if i<=j}; print('Lij',time.time()-T0,flush=True)
pickle.dump({'L00':L00,'Lii':Lii,'L0i':L0i,'Lij':Lij,'h':h,'mg':mg,'gd':gd,'gu':gu,'J':J,'jet':jet},open('lambda.pkl','wb'))
print('done',flush=True)
