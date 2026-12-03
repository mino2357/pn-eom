import sympy as sp, pickle
exec(open('lambda3.py').read().split("eta=sp.diag")[0].replace("T0=time.time()","T0=0"))
eta=sp.diag(-1,1,1,1)
def trn(ex,n=6):
    ex=sp.expand(ex); return sum(ex.coeff(e,k)*e**k for k in range(n+1))
hq=h.applyfunc(lambda x: trn(x,4))   # h^{00} to e^4, h^{0i} e^3, h^{ij} e^4
htr=sum(eta[m,m]*hq[m,m] for m in range(4))
gu=(eta+hq-eta*htr/2).applyfunc(trn)
hl=eta*hq*eta
gd=(eta-hl+eta*htr/2).applyfunc(trn)
R4=range(4)
dh=[[[D(hq[a,b],m) for m in R4] for b in R4] for a in R4]
def Lam(a,b,n=6):
    s=0
    for m in R4:
        for nn in R4:
            if hq[m,nn]!=0: s+=-hq[m,nn]*D(dh[a][b][m],nn)
            s+=dh[a][nn][m]*dh[b][m][nn]
    s=trn(s,n)
    for m in R4:
     for nn in R4:
      for l in R4:
       for tt in R4:
        s+=sp.Rational(1,2)*gu[a,b]*gd[m,nn]*dh[m][tt][l]*dh[nn][l][tt]
        s+=-gu[a,m]*gd[nn,tt]*dh[b][tt][l]*dh[nn][l][m]
        s+=-gu[b,m]*gd[nn,tt]*dh[a][tt][l]*dh[nn][l][m]
        s+=gd[m,nn]*gu[l,tt]*dh[a][m][l]*dh[b][nn][tt]
      s=trn(s,n)
    for m in R4:
     for nn in R4:
      c1=trn(2*gu[a,m]*gu[b,nn]-gu[a,b]*gu[m,nn],n)
      if c1==0: continue
      for l in R4:
       for tt in R4:
        c2=0
        for ee in R4:
         for p in R4:
          c2=2*gd[l,tt]*gd[ee,p]-gd[tt,ee]*gd[l,p]
          if c2==0: continue
          s+=sp.Rational(1,8)*c1*c2*dh[l][p][m]*dh[tt][ee][nn]
       s=trn(s,n)
    return trn(s,n)
L=Lam(0,0)+sum(Lam(i,i) for i in (1,2,3))
L=sp.expand(L)
pickle.dump(L,open('L00ii.pkl','wb'))
print('e^2:',L.coeff(e,2)); print('e^4:',sp.factor_terms(L.coeff(e,4)))
print('e^6 nterms:',len(sp.Add.make_args(L.coeff(e,6))))
