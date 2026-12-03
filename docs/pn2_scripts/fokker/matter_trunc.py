import sympy as sp
e=sp.symbols('epsilon'); V,W=sp.symbols('V W')
v=sp.symbols('v1:4'); Vi=sp.symbols('V_1:4')
Wm=sp.Matrix(3,3,lambda i,j: sp.Symbol('W_%d%d'%(min(i,j)+1,max(i,j)+1)))
Wtr=Wm[0,0]+Wm[1,1]+Wm[2,2]
ViVi=sum(a*a for a in Vi)
g00=-1+2*e**2*V-2*e**4*V**2+e**6*(-4*V*Wtr-4*V**3+8*ViVi)
g0i=[-4*e**3*Vi[i]+8*e**5*V*Vi[i] for i in range(3)]
gij=lambda i,j:(1 if i==j else 0)*(1+2*e**2*V+2*e**4*V**2)+4*e**4*Wm[i,j]
Q=-(g00+2*e*sum(g0i[i]*v[i] for i in range(3))+e**2*sum(gij(i,j)*v[i]*v[j] for i in range(3) for j in range(3)))
L=sp.expand(sp.series(-sp.sqrt(Q)/e**2,e,0,5).removeO())
v2=sp.Symbol('v2'); Vv=sp.Symbol('Vv'); Wvv=sp.Symbol('Wvv'); VV=sp.Symbol('ViVi'); Wt=sp.Symbol('Wkk')
# compare with expected covariant form
vsq=sum(a*a for a in v); Vdotv=sum(Vi[i]*v[i] for i in range(3)); Wv=sum(Wm[i,j]*v[i]*v[j] for i in range(3) for j in range(3))
exp4=vsq**3/16+sp.Rational(7,8)*V*vsq**2+sp.Rational(9,4)*V**2*vsq-sp.Rational(5,2)*V**3-2*V*Wtr-2*Vdotv*vsq+4*V*Vdotv+4*ViVi+2*Wv
print('e^4 check:',sp.expand(L.coeff(e,4)-exp4))
print('e^2:',sp.factor_terms(L.coeff(e,2)))
