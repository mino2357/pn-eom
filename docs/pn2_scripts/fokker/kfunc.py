# Find K(r1,r2; r12) with Delta_x K = g = ln(r1+r2+r12), ansatz polynomial*g + polynomial*... 
import sympy as sp, itertools
r1,r2,r12=sp.symbols('r1 r2 r12',positive=True)
S=r1+r2+r12; g=sp.log(S)
def lap(f):
    f1=sp.diff(f,r1); f2=sp.diff(f,r2)
    c=(r1**2+r2**2-r12**2)/(2*r1*r2)
    return sp.diff(f,r1,2)+2*f1/r1+sp.diff(f,r2,2)+2*f2/r2+2*sp.diff(f,r1,r2)*c
mons=[r1**a*r2**b*r12**c for a in range(3) for b in range(3) for c in range(3) if a+b+c==2]
A=sp.symbols('A0:%d'%len(mons)); B=sp.symbols('B0:%d'%len(mons))
K=sum(a*m for a,m in zip(A,mons))*g+sum(b*m for b,m in zip(B,mons))
res=sp.simplify(sp.together(lap(K)-g))
num=sp.numer(sp.together(sp.expand(res)))
# separate log and non-log parts
L=sp.Symbol('L')
num=sp.expand(num.subs(sp.log(S),L))
eqs=sp.Poly(num,r1,r2,L).coeffs()
sol=sp.solve(eqs,A+B,dict=True)
print(sol)
if sol:
    Ks=sp.factor(K.subs(sol[0]))
    print('K =',Ks)
    print('check:',sp.simplify(lap(K.subs(sol[0]))-g))
