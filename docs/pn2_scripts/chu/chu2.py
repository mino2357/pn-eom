# Chu (2009) eq. (42) two-body 2PN Lagrangian (harmonic), EL equations, order reduction, compare with our eq. (7.3).
import sympy as sp
G,M1,M2,e=sp.symbols('G M1 M2 epsilon',positive=True)
t=sp.Symbol('t')
X={1:[sp.Function(f'x1{c}')(t) for c in 'xyz'],2:[sp.Function(f'x2{c}')(t) for c in 'xyz']}
M={1:M1,2:M2}
dot=lambda A,B: sum(a*b for a,b in zip(A,B))
V={a:[sp.diff(c,t) for c in X[a]] for a in (1,2)}
A={a:[sp.diff(c,t,2) for c in X[a]] for a in (1,2)}
def Rv(a,b): return [X[a][k]-X[b][k] for k in range(3)]
def pair(a,b):
    Rab=Rv(a,b); Rba=Rv(b,a); R=sp.sqrt(dot(Rab,Rab)); va,vb,aa,ab=V[a],V[b],A[a],A[b]
    Ma,Mb=M[a],M[b]; va2=dot(va,va); vb2=dot(vb,vb); vab=dot(va,vb)
    T1=(G*Ma*Mb/R)*( dot(Rab,va)*(sp.Rational(7,4)*dot(va,ab)-sp.Rational(3,2)*dot(vb,ab))
        +dot(Rba,vb)*(sp.Rational(7,4)*dot(vb,aa)-sp.Rational(3,2)*dot(va,aa))
        -sp.Rational(1,8)*(dot(Rab,va)/R)**2*(dot(Rba,ab)+vb2)-sp.Rational(1,8)*(dot(Rba,vb)/R)**2*(dot(Rab,aa)+va2)
        +sp.Rational(3,4)*(va2+vb2-2*vab)*dot(Rab,va)*dot(Rba,vb)/R**2+sp.Rational(3,8)*dot(Rab,va)**2*dot(Rba,vb)**2/R**4
        +sp.Rational(1,8)*(dot(Rba,ab)*va2+dot(Rab,aa)*vb2)+sp.Rational(1,8)*dot(Rab,aa)*dot(Rba,ab)
        +sp.Rational(15,8)*dot(aa,ab)*R**2+sp.Rational(7,8)*(va2**2+vb2**2)+sp.Rational(1,4)*vab**2+sp.Rational(3,8)*va2*vb2
        -sp.Rational(5,4)*(va2+vb2)*vab)
    T2=(G**2*Ma*Mb/R**2)*( -sp.Rational(3,2)*(Ma*dot(Rba,vb)**2+Mb*dot(Rab,va)**2)/R**2-2*(Ma+Mb)*dot(Rab,va)*dot(Rba,vb)/R**2
        -(2*Ma+Mb)*dot(Rab,aa)-(2*Mb+Ma)*dot(Rba,ab)+va2*(2*Ma+sp.Rational(11,4)*Mb)+vb2*(2*Mb+sp.Rational(11,4)*Ma)
        -sp.Rational(9,2)*vab*(Ma+Mb))
    T3=-(G**3*Ma*Mb/R**3)*(Ma*Mb+sp.Rational(3,2)*(Ma**2+Mb**2))
    return T1+T2+T3
def L1(a,b):
    Rab=Rv(a,b); R=sp.sqrt(dot(Rab,Rab)); va,vb=V[a],V[b]; Ma,Mb=M[a],M[b]
    return (G*Ma*Mb/(2*R))*(3*(dot(va,va)+dot(vb,vb))-7*dot(va,vb)-dot(Rab,va)*dot(Rab,vb)/R**2) - G**2*Ma*Mb*(Ma+Mb)/(2*R**2)
L=sum(M[a]*dot(V[a],V[a])/2 for a in (1,2))+G*M1*M2/sp.sqrt(dot(Rv(1,2),Rv(1,2)))
L+=e**2*(sum(M[a]*dot(V[a],V[a])**2/8 for a in (1,2))+L1(1,2))
L+=e**4*(sum(M[a]*dot(V[a],V[a])**3/16 for a in (1,2))+sp.Rational(1,2)*(pair(1,2)+pair(2,1)))
# EL for body 1: d/dt dL/dv - dL/dx + d2/dt2 dL/da... generalized: sum_s (-d/dt)^s dL/d(x^(s))
EL=[]
for k in range(3):
    xk=X[1][k]
    e0=sp.diff(L,xk); e1=sp.diff(L,sp.diff(xk,t)); e2=sp.diff(L,sp.diff(xk,t,2))
    EL.append(e0-sp.diff(e1,t)+sp.diff(e2,t,2))
# replace by symbols and solve perturbatively for a1
subs={}; sym={}
names=['x','v','a','b','c']
for a in (1,2):
    for k,cc in enumerate('xyz'):
        f=X[a][k]
        for o in range(4,-1,-1):
            s=sp.Symbol(f'{names[o]}{a}{cc}'); sym[(a,o,k)]=s
            subs[sp.diff(f,t,o) if o>0 else f]=s
EL=[ex.subs(subs) for ex in EL]
import pickle; pickle.dump((EL,sym),open('chu2_EL.pkl','wb'))
print('EL built')
