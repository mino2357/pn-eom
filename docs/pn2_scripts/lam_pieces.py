import sympy as sp
exec(open('l00ii.py').read().split("def Lam(")[0])
def pieces(a,b,n):
    P=[0]*7
    for m in R4:
        for nn in R4:
            if hq[m,nn]!=0: P[0]+=-hq[m,nn]*D(dh[a][b][m],nn)
            P[1]+=dh[a][nn][m]*dh[b][m][nn]
    for m in R4:
     for nn in R4:
      for l in R4:
       for tt in R4:
        P[2]+=sp.Rational(1,2)*gu[a,b]*gd[m,nn]*dh[m][tt][l]*dh[nn][l][tt]
        P[3]+=-gu[a,m]*gd[nn,tt]*dh[b][tt][l]*dh[nn][l][m]
        P[4]+=-gu[b,m]*gd[nn,tt]*dh[a][tt][l]*dh[nn][l][m]
        P[5]+=gd[m,nn]*gu[l,tt]*dh[a][m][l]*dh[b][nn][tt]
      P=[trn(x,n) for x in P]
    for m in R4:
     for nn in R4:
      c1=trn(2*gu[a,m]*gu[b,nn]-gu[a,b]*gu[m,nn],n)
      if c1==0: continue
      for l in R4:
       for tt in R4:
        for ee in R4:
         for p in R4:
          c2=2*gd[l,tt]*gd[ee,p]-gd[tt,ee]*gd[l,p]
          if c2==0: continue
          P[6]+=sp.Rational(1,8)*c1*c2*dh[l][p][m]*dh[tt][ee][nn]
       P[6]=trn(P[6],n)
    return [trn(x,n) for x in P]
names=['-h^{mn}d_m d_n h','d_m h^{an} d_n h^{bm}','(1/2)g^{ab}g_{lm}dh dh','-g^{al}g_{mn}dh dh','-g^{bl}g_{mn}dh dh','g_{lm}g^{nr}dh dh','(1/8)(..)(..)dh dh']
tot=[0]*7
for a in range(4):
    p=pieces(a,a,6)
    tot=[tot[i]+p[i] for i in range(7)]
print('Lambda^{00}+Lambda^{ii}, order c^-4 and c^-6, by piece:')
for i in range(7):
    print(names[i],'| c^-4:',sp.factor_terms(tot[i].coeff(e,4)),'| c^-6:',sp.factor_terms(tot[i].coeff(e,6)))
p=pieces(0,1,5)
print('Lambda^{0x}, c^-5 by piece:')
for i in range(7): print(names[i],'|',sp.factor_terms(p[i].coeff(e,5)))
p=pieces(1,2,4); q=pieces(1,1,4)
print('Lambda^{xy}, Lambda^{xx}, c^-4 by piece:')
for i in range(7): print(names[i],'|',sp.factor_terms(p[i].coeff(e,4)),'|',sp.factor_terms(q[i].coeff(e,4)))
