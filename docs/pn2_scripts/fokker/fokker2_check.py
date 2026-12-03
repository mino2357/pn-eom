import sympy as sp, pickle
from fokker_L import *
M1,M2=sp.symbols('M1 M2',positive=True)
X=[[sp.Function(f'x{a+1}{c}')(t) for c in 'xyz'] for a in range(2)]
L0,L2,L4=build(2,[M1,M2],X)
L=L0+e**2*L2+e**4*L4
EL=[]
for k in range(3):
    xk=X[0][k]
    EL.append(sp.diff(L,xk)-sp.diff(sp.diff(L,sp.diff(xk,t)),t)+sp.diff(sp.diff(L,sp.diff(xk,t,2)),t,2))
names=['x','v','a','b','c']; subs={}; sym={}
for a in (1,2):
    for k,cc in enumerate('xyz'):
        f=X[a-1][k]
        for o in range(4,-1,-1):
            s=sp.Symbol(f'{names[o]}{a}{cc}'); sym[(a,o,k)]=s
            subs[sp.diff(f,t,o) if o>0 else f]=s
EL=[ex.subs(subs) for ex in EL]
pickle.dump((EL,sym),open('fokker2_EL.pkl','wb')); print('EL built')
