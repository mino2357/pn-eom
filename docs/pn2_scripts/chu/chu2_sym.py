import sympy as sp, pickle, random
EL,sym=pickle.load(open('chu2_EL.pkl','rb'))
G,M1,M2,e=sp.symbols('G M1 M2 epsilon',positive=True)
random.seed(5)
R=lambda: sp.Rational(random.randint(-9,9),7)
num={G:1,M1:sp.Rational(3,2),M2:sp.Rational(5,7)}
x1=[0,0,0]; x2=[-2,-3,-6]            # r12 = 7
v1=list(sp.symbols("p1:4")); v2=list(sp.symbols("q1:4"))
for k in range(3):
    num[sym[(1,0,k)]]=x1[k]; num[sym[(2,0,k)]]=x2[k]; num[sym[(1,1,k)]]=v1[k]; num[sym[(2,1,k)]]=v2[k]
# Newtonian acceleration and its time derivatives via symbolic time functions
t=sp.Symbol('t')
y={a:[sp.Function(f'y{a}{c}')(t) for c in 'xyz'] for a in (1,2)}
mm={1:M1,2:M2}
def aN(a):
    b=3-a; d=[y[a][k]-y[b][k] for k in range(3)]; r=sp.sqrt(sum(q*q for q in d))
    return [-G*mm[b]*d[k]/r**3 for k in range(3)]
aNs={a:aN(a) for a in (1,2)}
def evalt(ex,order_acc):
    # replace derivatives: x->num, v->num, a->aN (recursively)
    rep={}
    for a in (1,2):
        for k in range(3):
            rep[sp.diff(y[a][k],t,2)]=aNs[a][k]
    ex=ex
    for _ in range(3): ex=ex.subs(rep)
    rep2={}
    for a in (1,2):
        for k in range(3):
            rep2[sp.diff(y[a][k],t)]=[v1,v2][a-1][k]
    ex=ex.subs(rep2)
    rep3={y[a][k]:[x1,x2][a-1][k] for a in (1,2) for k in range(3)}
    return sp.expand(ex.subs(rep3).subs(num))
bN={a:[evalt(sp.diff(aNs[a][k],t),0) for k in range(3)] for a in (1,2)}
cN={a:[evalt(sp.diff(aNs[a][k],t,2),0) for k in range(3)] for a in (1,2)}
aNv={a:[evalt(aNs[a][k],0) for k in range(3)] for a in (1,2)}
# 1PN accelerations from our eq (7.3), general vector form
def acc(m1,m2,n,va,vb,r):
    dot=lambda A,B: sum(p*q for p,q in zip(A,B))
    nv1,nv2=dot(n,va),dot(n,vb); v12=[va[k]-vb[k] for k in range(3)]
    a0=[-m2*n[k]/r**2 for k in range(3)]
    c2n=5*m1*m2/r**3+4*m2**2/r**3+m2/r**2*(sp.Rational(3,2)*nv2**2-dot(va,va)+4*dot(va,vb)-2*dot(vb,vb))
    c2v=m2/r**2*(4*nv1-3*nv2)
    s=lambda X: dot(X,X)
    v1s,v2s,v1v2=s(va),s(vb),dot(va,vb)
    c4n=(-sp.Rational(57,4)*m1**2*m2/r**4-sp.Rational(69,2)*m1*m2**2/r**4-9*m2**3/r**4
         +m2/r**2*(-sp.Rational(15,8)*nv2**4+sp.Rational(3,2)*nv2**2*v1s-6*nv2**2*v1v2-2*v1v2**2+sp.Rational(9,2)*nv2**2*v2s+4*v1v2*v2s-2*v2s**2)
         +m1*m2/r**3*(sp.Rational(39,2)*nv1**2-39*nv1*nv2+sp.Rational(17,2)*nv2**2-sp.Rational(15,4)*v1s-sp.Rational(5,2)*v1v2+sp.Rational(5,4)*v2s)
         +m2**2/r**3*(2*nv1**2-4*nv1*nv2-6*nv2**2-8*v1v2+4*v2s))
    c4v=(m2**2/r**3*(-2*nv1-2*nv2)+m1*m2/r**3*(-sp.Rational(63,4)*nv1+sp.Rational(55,4)*nv2)
         +m2/r**2*(-6*nv1*nv2**2+sp.Rational(9,2)*nv2**3+nv2*v1s-4*nv1*v1v2+4*nv2*v1v2+4*nv1*v2s-5*nv2*v2s))
    return [a0[k]+e**2*(c2n*n[k]+c2v*v12[k])+e**4*(c4n*n[k]+c4v*v12[k]) for k in range(3)]
r=7; n12=[sp.Rational(x1[k]-x2[k],r) for k in range(3)]
m1n,m2n=num[M1],num[M2]
ours1=acc(m1n,m2n,n12,v1,v2,r)
ours2=acc(m2n,m1n,[-q for q in n12],v2,v1,r)
A=sp.symbols('A0:3'); A2=sp.symbols('B0:3'); A4=sp.symbols('C0:3')
rep={}
for k in range(3):
    rep[sym[(1,2,k)]]=aNv[1][k]+e**2*A2[k]+e**4*A4[k]
    rep[sym[(2,2,k)]]=sp.expand(ours2[k])
    rep[sym[(1,3,k)]]=bN[1][k]; rep[sym[(2,3,k)]]=bN[2][k]
    rep[sym[(1,4,k)]]=cN[1][k]; rep[sym[(2,4,k)]]=cN[2][k]
E=[sp.expand(sp.series(ex.subs(num).subs(rep),e,0,5).removeO()) for ex in EL]
sol=sp.solve([E[k].coeff(e,2) for k in range(3)],A2)
sol.update(sp.solve([E[k].coeff(e,4).subs(sol) for k in range(3)],A4))
for k in range(3):
    print('k',k,' newton diff',sp.simplify(E[k].coeff(e,0)),' 1PN diff',sp.simplify(sol[A2[k]]-sp.expand(ours1[k]).coeff(e,2)),
          ' 2PN diff',sp.simplify(sol[A4[k]]-sp.expand(ours1[k]).coeff(e,4)))
print('---- structure of 2PN difference (Chu - ours), n12 =',n12)
for k in range(3):
    d=sp.expand(sol[A4[k]]-sp.expand(ours1[k]).coeff(e,4))
    print(k, sp.factor(d))
