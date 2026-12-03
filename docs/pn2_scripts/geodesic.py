# Lagrangian L=-m c^2 sqrt(-g_{mu nu} v^mu v^nu /c^2) with the 2PN metric, expanded.
import sympy as sp
e=sp.symbols('epsilon')
V,X_,=sp.symbols('V Xhat')
v=sp.symbols('v1:4'); Vi=sp.symbols('V_1:4'); Ri=sp.symbols('R_1:4')
W=sp.Matrix(3,3,lambda i,j: sp.Symbol('W_%d%d'%(min(i,j)+1,max(i,j)+1)))
v2=sum(a*a for a in v)
g00=-1+2*e**2*V-2*e**4*V**2+8*e**6*(X_+sum(a*a for a in Vi)+V**3/6)
g0i=[-4*e**3*Vi[i]-8*e**5*Ri[i] for i in range(3)]
gij=lambda i,j:(1 if i==j else 0)*(1+2*e**2*V+2*e**4*V**2)+4*e**4*W[i,j]
# -g_{mu nu}v^mu v^nu/c^2 with v^0=c, v^i: 
Q=-(g00+2*e*sum(g0i[i]*v[i] for i in range(3))+e**2*sum(gij(i,j)*v[i]*v[j] for i in range(3) for j in range(3)))
L=-sp.sqrt(Q)/e**2      # L/m
Ls=sp.series(L,e,0,7).removeO()
Ls=sp.expand(Ls)
for k in range(0,7,2):
    print('c^-%d:'%k, sp.factor_terms(Ls.coeff(e,k-2)) if k>=2 else Ls.coeff(e,-2))
# momentum P_i = dL/dv^i, force F_i = dL/dy^i (symbolic: gradients of potentials)
P=[sp.expand(sp.diff(Ls,v[i])) for i in range(3)]
print('P_1 =',sp.collect(P[0],e))
