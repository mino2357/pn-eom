import sympy as sp, pickle, time
from dalg import *
T0=time.time()
def log(*a): print('[%.0fs]'%(time.time()-T0),*a,flush=True)
I3=range(3)
nv1=dot(n12,v1); nv2=dot(n12,v2); v1s=dot(v1,v1); v2s=dot(v2,v2); v1v2=dot(v1,v2)
# ---- regularized values at the bodies (general vector form, derived by hand; checked below) ----
V1N=G*m2/r12; V2N=G*m1/r12
V1_1pn=G*m2/r12+e**2*G*m2*(sp.Rational(3,2)*v2s/r12-G*m1/r12**2+(v2s-nv2**2)/(2*r12)-dot(n12,a2)/2)
V2_1pn=G*m1/r12+e**2*G*m1*(sp.Rational(3,2)*v1s/r12-G*m2/r12**2+(v1s-nv1**2)/(2*r12)+dot(n12,a1)/2)
Vi1=[G*m2*v2[k]/r12 for k in I3]; Vi2=[G*m1*v1[k]/r12 for k in I3]
Wkk1=-2*G*m2*v2s/r12-G**2*(m2**2-2*m1*m2)/(2*r12**2)
Wkk2=-2*G*m1*v1s/r12-G**2*(m1**2-2*m1*m2)/(2*r12**2)
def mutilde(m,Va,Via,Wkka,va):
    vs=dot(va,va)
    mg=1+4*Va*e**2+(8*Va**2+4*Wkka)*e**4
    sq=1-(vs/2+Va)*e**2-(vs**2/8+sp.Rational(3,2)*Va*vs-Va**2/2-4*dot(Via,va))*e**4
    ex=m*(1+vs*e**2)/(sp.sqrt(mg)*sq)
    return sp.expand(sp.series(ex,e,0,5).removeO())
mt1=mutilde(m1,V2_1pn.subs({**{a2[k]:a1[k] for k in I3}}) if False else V1_1pn,Vi1,Wkk1,v1)  # placeholder (self coeff irrelevant)
mt1=m1*(1+e**2*(sp.Rational(3,2)*v1s-V1N))
mt2=mutilde(m2,V2_1pn,Vi2,Wkk2,v2)
mt2_1=sp.expand(sp.series(mt2,e,0,3).removeO())
log('mutilde2 =',sp.collect(mt2,e))
# ---- fields ----
Vf=G*mt1/r1+G*mt2/r2+G*e**2/2*Dt(Dt(mt1*r1+mt2_1*r2))+G*e**4/24*Dt(Dt(Dt(Dt(m1*r1**3+m2*r2**3))))
mu1_=m1*(1+e**2*(v1s/2-V1N)); mu2_=m2*(1+e**2*(v2s/2-V2N))
Vif=[G*mu1_*v1[k]/r1+G*mu2_*v2[k]/r2+G*e**2/2*Dt(Dt(m1*v1[k]*r1+m2*v2[k]*r2)) for k in I3]
D12=[[dy(dy(g12,2,j),1,i) for j in I3] for i in I3]     # d_{1i} d_{2j} g
def Dself(n,rr): return [[(dl(i,j)-n[i]*n[j])/(4*rr**2) for j in I3] for i in I3]
D11=Dself(n1,r1); D22=Dself(n2,r2)
Wf=[[G*m1*(v1[i]*v1[j]-dl(i,j)*v1s)/r1+G*m2*(v2[i]*v2[j]-dl(i,j)*v2s)/r2
     -G**2*(m1**2*D11[i][j]+m2**2*D22[i][j]+m1*m2*(D12[i][j]+D12[j][i])) for j in I3] for i in I3]
def Dab(a,b,k,i):
    if a==1 and b==1: return D11[k][i]
    if a==2 and b==2: return D22[k][i]
    if a==1 and b==2: return D12[k][i]
    return D12[i][k]   # D(2,1)_{ki}= d_{2k} d_{1i} g = D12_{ik}
mm={1:m1,2:m2}; vv={1:v1,2:v2}
Rf=[G*m1*(V1N*v1[i]-Vi1[i])/r1+G*m2*(V2N*v2[i]-Vi2[i])/r2
    +sum(G**2*mm[a]*mm[b]*sum((-2*vv[b][k]+sp.Rational(3,2)*vv[a][k])*Dab(a,b,k,i) for k in I3) for a in (1,2) for b in (1,2)) for i in I3]
log('fields built')
def comov(F): return Dt(F)+sum(v1[k]*dx(F,k) for k in I3)
def trunc(ex,n):
    ex=sp.expand(ex); return sum(ex.coeff(e,k)*e**k for k in range(n+1))
def regs(F,n):
    F=trunc(F,n); return sp.expand(sum(reg1(F.coeff(e,k))*e**k for k in range(n+1)))
res={}
res['V']=regs(Vf,2); log('V',res['V'])
res['dV']=[regs(dx(Vf,k),4) for k in I3]; log('dV')
res['DV']=regs(comov(Vf),2); log('DV')
res['Vi']=[regs(Vif[i],2) for i in I3]
res['dVi']=[[regs(dx(Vif[i],k),2) for k in I3] for i in I3]
res['DVi']=[regs(comov(Vif[i]),2) for i in I3]; log('Vi')
res['W']=[[reg1(Wf[i][j]) for j in I3] for i in I3]
res['dW']=[[[reg1(dx(Wf[i][j],k)) for k in I3] for j in I3] for i in I3]
res['DW']=[[reg1(comov(Wf[i][j])) for j in I3] for i in I3]; log('W')
res['R']=[reg1(Rf[i]) for i in I3]
res['dR']=[[reg1(dx(Rf[i],k)) for k in I3] for i in I3]
res['DR']=[reg1(comov(Rf[i])) for i in I3]; log('R')
pickle.dump(res,open('regs.pkl','wb'))
