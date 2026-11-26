import sympy as sp, pickle
from dalg import *
I3=range(3)
mm={1:m1,2:m2}; vv={1:v1,2:v2}; aa={1:a1,2:a2}
rr={1:r1,2:r2}; nnv={1:n1,2:n2}
def E(a,b,i,j):
    if a==b: n=nnv[a]; return (dl(i,j)-3*n[i]*n[j])/(4*rr[a]**2)
    return dy(dy(g12,b,j),b,i)
def F(a,b,i):
    if a==b: return nnv[a][i]/(2*rr[a])
    return -dy(g12,b,i)
def D(a,b,i,j):
    if a==b: n=nnv[a]; return (dl(i,j)-n[i]*n[j])/(4*rr[a]**2)
    if a==1: return dy(dy(g12,2,j),1,i)
    return dy(dy(g12,1,j),2,i)
pieces={}
pieces['X1']=G*m2*dot(v2,v2)*(G*m1/r12)/r2
pairs=[(1,2),(2,1),(2,2)]   # (1,1) gives no contribution to (d X)_1
def S(f): return sum(f(a,b) for a,b in pairs)
pieces['X2']=S(lambda a,b:-2*G**2*mm[a]*mm[b]*sum(vv[a][i]*vv[b][j]*E(a,b,i,j) for i in I3 for j in I3))
pieces['X3']=S(lambda a,b:G**2*mm[a]*mm[b]*(sum(vv[b][i]*vv[b][j]*E(a,b,i,j) for i in I3 for j in I3)-sum(aa[b][i]*F(a,b,i) for i in I3)))
pieces['X4']=S(lambda a,b:sp.Rational(3,2)*G**2*mm[a]*mm[b]*sum(vv[a][i]*vv[b][j]*D(a,b,i,j) for i in I3 for j in I3))
pieces['X5']=S(lambda a,b:-2*G**2*mm[a]*mm[b]*sum(vv[a][j]*vv[b][i]*D(a,b,i,j) for i in I3 for j in I3))
pieces['X6c']=S(lambda a,b:G**2*mm[a]*mm[b]*sum((vv[a][i]*vv[a][j]-dl(i,j)*dot(vv[a],vv[a]))*E(a,b,i,j) for i in I3 for j in I3))
out={}
tot=[0,0,0]
for k,pc in pieces.items():
    gk=[sp.factor(reg1(dx(pc,c))) for c in I3]
    out[k]=gk; print(k,gk,flush=True)
    tot=[tot[c]+gk[c] for c in I3]
R=sp.Symbol('R',positive=True)
G3=[0,0,G**3*(-2*m1*m2**2-m2**3/4)/R**4]
out['X6nc']=G3
tot=[sp.expand(tot[c]+G3[c]) for c in I3]
out['total']=tot
pickle.dump(out,open('xhat.pkl','wb'))
print('total',tot)
