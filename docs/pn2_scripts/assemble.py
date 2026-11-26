import sympy as sp, pickle
from dalg import *
I3=range(3)
res=pickle.load(open('regs.pkl','rb')); xh=pickle.load(open('xhat.pkl','rb'))
R=sp.Symbol('R',positive=True)
# Lagrangian per unit mass, as function of regularized symbols
Vs=sp.Symbol('Vs'); Vis=sp.symbols('Vs1:4'); Rs=sp.symbols('Rs1:4'); Xs=sp.Symbol('Xs')
Ws=sp.Matrix(3,3,lambda i,j: sp.Symbol('Ws%d%d'%(min(i,j),max(i,j))))
vs=v1; v2_=dot(vs,vs); Vv=dot(Vis,vs)
L=(v2_/2+Vs+e**2*(v2_**2/8+sp.Rational(3,2)*Vs*v2_-Vs**2/2-4*Vv)
   +e**4*(v2_**3/16+sp.Rational(7,8)*Vs*v2_**2+sp.Rational(9,4)*Vs**2*v2_+Vs**3/6-2*Vv*v2_-4*Vs*Vv
          +4*dot(Vis,Vis)+2*sum(Ws[i,j]*vs[i]*vs[j] for i in I3 for j in I3)+4*Xs-8*dot(Rs,vs)))
U=[Vs]+list(Vis)+[Ws[i,j] for i in I3 for j in I3 if i<=j]+list(Rs)+[Xs]
val={Vs:res['V']}; grad={Vs:res['dV']}; com={Vs:res['DV']}
for i in I3:
    val[Vis[i]]=res['Vi'][i]; grad[Vis[i]]=res['dVi'][i]; com[Vis[i]]=res['DVi'][i]
    val[Rs[i]]=res['R'][i]; grad[Rs[i]]=res['dR'][i]; com[Rs[i]]=res['DR'][i]
    for j in I3:
        if i<=j:
            val[Ws[i,j]]=res['W'][i][j]; grad[Ws[i,j]]=res['dW'][i][j]; com[Ws[i,j]]=res['DW'][i][j]
grad[Xs]=xh['total']; val[Xs]=0; com[Xs]=0
A=sp.symbols('A1:4')   # unknown acceleration of body 1
E=[]
for k in I3:
    pk=sp.diff(L,vs[k])
    dpdt=sum(sp.diff(pk,u)*com[u] for u in U)+sum(sp.diff(pk,vs[j])*A[j] for j in I3)
    fk=sum(sp.diff(L,u)*grad[u][k] for u in U)
    E.append(dpdt-fk)
sub=dict(val)
E=[sp.expand(ex.subs(sub)) for ex in E]
def tr(ex,n=4):
    ex=sp.expand(ex); return sum(ex.coeff(e,k)*e**k for k in range(n+1))
E=[tr(ex) for ex in E]
# order-reduced accelerations (general vector form) for a1,a2 inside potentials
nv1=dot(n12,v1); nv2=dot(n12,v2); v12=[v1[k]-v2[k] for k in I3]
def acc1(m1_,m2_,n,v1_,v2_,nv1_,nv2_,v12_,r):
    a0=[-G*m2_*n[k]/r**2 for k in I3]
    s=(5*G**2*m1_*m2_/r**3+4*G**2*m2_**2/r**3+G*m2_/r**2*(sp.Rational(3,2)*nv2_**2-dot(v1_,v1_)+4*dot(v1_,v2_)-2*dot(v2_,v2_)))
    a1p=[s*n[k]+G*m2_/r**2*(4*nv1_-3*nv2_)*v12_[k] for k in I3]
    return a0,a1p
a1N,a1P=acc1(m1,m2,n12,v1,v2,nv1,nv2,v12,r12)
mn12=[-x for x in n12]; v21=[-x for x in v12]
a2N,a2P=acc1(m2,m1,mn12,v2,v1,-nv2,-nv1,v21,r12)
b1N=[Dt(x) for x in a1N]; b2N=[Dt(x) for x in a2N]
asub={}
for k in I3:
    asub[a2[k]]=a2N[k]+e**2*a2P[k]; asub[a1[k]]=a1N[k]+e**2*a1P[k]
    asub[b1[k]]=b1N[k]; asub[b2[k]]=b2N[k]
cs1=[Dt(x) for x in b1N]; cs2=[Dt(x) for x in b2N]
for k in I3:
    asub[c1[k]]=cs1[k]; asub[c2[k]]=cs2[k]
# substitute (frame) -- note res are already in frame; asub must be framed
asub={k_:frame(sp.expand(v_)).subs({b1[i]:0 for i in I3}) for k_,v_ in asub.items()}
# b's inside asub already eliminated since a_N depend only on y,v; Dt of a_N gives a's -> replace by a_N
asub2={}
for k_,v_ in asub.items():
    w=v_
    for _ in range(3):
        w=w.subs({a1[i]:frame(a1N[i]) for i in I3}).subs({a2[i]:frame(a2N[i]) for i in I3})
        w=w.subs({b1[i]:frame(b1N[i]) for i in I3}).subs({b2[i]:frame(b2N[i]) for i in I3})
    asub2[k_]=sp.expand(w.subs(r12,R))
E=[tr(sp.expand(ex.subs(asub2,simultaneous=True))) for ex in E]
assert not any(ex.has(a1[0],a2[0],b1[0],b2[0],c1[0],c2[0]) for ex in E)
# solve E=0 for A perturbatively
M=sp.Matrix(3,3,lambda k,j: sp.expand(sp.diff(E[k],A[j])))
B=sp.Matrix([sp.expand(E[k].subs({A[j]:0 for j in I3})) for k in I3])
M2=M.applyfunc(lambda x: x.coeff(e,2)); M4=M.applyfunc(lambda x: x.coeff(e,4))
assert M.applyfunc(lambda x: x.coeff(e,0))==sp.eye(3)
Minv=sp.eye(3)-e**2*M2+e**4*(M2*M2-M4)
accv=-(Minv*B)
acc=[tr(accv[k]) for k in I3]
pickle.dump(acc,open('acc.pkl','wb'))
# literature (Blanchet LRR eq.203) in frame n12=(0,0,1), r12=R
n=(0,0,1); nv1f=v1[2]; nv2f=v2[2]
def lit():
    v1s=dot(v1,v1); v2s=dot(v2,v2); v1v2=dot(v1,v2); r=R
    a=[-G*m2*n[k]/r**2 for k in I3]
    c2n=5*G**2*m1*m2/r**3+4*G**2*m2**2/r**3+G*m2/r**2*(sp.Rational(3,2)*nv2f**2-v1s+4*v1v2-2*v2s)
    c2v=G*m2/r**2*(4*nv1f-3*nv2f)
    c4n=(-sp.Rational(57,4)*G**3*m1**2*m2/r**4-sp.Rational(69,2)*G**3*m1*m2**2/r**4-9*G**3*m2**3/r**4
         +G*m2/r**2*(-sp.Rational(15,8)*nv2f**4+sp.Rational(3,2)*nv2f**2*v1s-6*nv2f**2*v1v2-2*v1v2**2+sp.Rational(9,2)*nv2f**2*v2s+4*v1v2*v2s-2*v2s**2)
         +G**2*m1*m2/r**3*(sp.Rational(39,2)*nv1f**2-39*nv1f*nv2f+sp.Rational(17,2)*nv2f**2-sp.Rational(15,4)*v1s-sp.Rational(5,2)*v1v2+sp.Rational(5,4)*v2s)
         +G**2*m2**2/r**3*(2*nv1f**2-4*nv1f*nv2f-6*nv2f**2-8*v1v2+4*v2s))
    c4v=(G**2*m2**2/r**3*(-2*nv1f-2*nv2f)+G**2*m1*m2/r**3*(-sp.Rational(63,4)*nv1f+sp.Rational(55,4)*nv2f)
         +G*m2/r**2*(-6*nv1f*nv2f**2+sp.Rational(9,2)*nv2f**3+nv2f*v1s-4*nv1f*v1v2+4*nv2f*v1v2+4*nv1f*v2s-5*nv2f*v2s))
    return [sp.expand(a[k]+e**2*(c2n*n[k]+c2v*(v1[k]-v2[k]))+e**4*(c4n*n[k]+c4v*(v1[k]-v2[k]))) for k in I3]
L_=lit()
for k in I3:
    d_=sp.expand(acc[k]-L_[k])
    print('component',k,': c^0 diff',sp.simplify(d_.coeff(e,0)),'| c^-2 diff',sp.simplify(d_.coeff(e,2)),'| c^-4 diff',sp.factor(d_.coeff(e,4)))
