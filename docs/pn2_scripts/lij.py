import sympy as sp
exec(open('lambda3.py').read().split("eta=sp.diag")[0].replace("T0=time.time()","T0=0"))
eta=sp.diag(-1,1,1,1)
hq=sp.zeros(4,4)
hq[0,0]=-4*e**2*V
for i in range(3): hq[0,i+1]=hq[i+1,0]=-4*e**3*Vi[i]
R4=range(4)
dh=[[[D(hq[a,b],m) for m in R4] for b in R4] for a in R4]
gu=gd=eta
def Lam2(a,b):
    s=0
    for m in R4:
        for nn in R4:
            if hq[m,nn]!=0: s+=-hq[m,nn]*D(dh[a][b][m],nn)
            s+=dh[a][nn][m]*dh[b][m][nn]
    for m in R4:
     for nn in R4:
      for l in R4:
       for tt in R4:
        s+=sp.Rational(1,2)*gu[a,b]*gd[m,nn]*dh[m][tt][l]*dh[nn][l][tt]
        s+=-gu[a,m]*gd[nn,tt]*dh[b][tt][l]*dh[nn][l][m]
        s+=-gu[b,m]*gd[nn,tt]*dh[a][tt][l]*dh[nn][l][m]
        s+=gd[m,nn]*gu[l,tt]*dh[a][m][l]*dh[b][nn][tt]
    for m in R4:
     for nn in R4:
      c1=2*gu[a,m]*gu[b,nn]-gu[a,b]*gu[m,nn]
      if c1==0: continue
      for l in R4:
       for tt in R4:
        for ee in R4:
         for p in R4:
          c2=2*gd[l,tt]*gd[ee,p]-gd[tt,ee]*gd[l,p]
          if c2==0: continue
          s+=sp.Rational(1,8)*c1*c2*dh[l][p][m]*dh[tt][ee][nn]
    return sp.expand(s)
L=Lam2(1,1); print("Lxx e4:",sp.factor_terms(L.coeff(e,4))); L=Lam2(1,2); print("Lxy e4:",sp.factor_terms(L.coeff(e,4)))
raise SystemExit
print('Lambda^{0x} e^5 :', sp.factor_terms(L.coeff(e,5)))
