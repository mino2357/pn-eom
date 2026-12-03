# 3PN: point-particle Lagrangian  L_a/m_a = -c^2 sqrt(-g_{mu nu} v^mu v^nu / c^2)  in the metric built from the truncated field
#   h00+hii = -4V/c^2 - 8V^2/c^4,   h0i = -4V_i/c^3 - 8(R_i + V V_i)/c^5,   hij = -4(W_ij - delta_ij W/2)/c^4
# g_{mu nu} = sqrt(-det(gothic^{..})) * (gothic^{..})^{-1}.   Output: metric through the needed orders, L through c^-6 in invariant form.
import sympy as sp, itertools, random
e=sp.symbols('epsilon'); V=sp.Symbol('V')
v=sp.symbols('v1:4'); Vi=sp.symbols('V_1:4'); Ri=sp.symbols('R_1:4')
Wm=sp.Matrix(3,3,lambda i,j: sp.Symbol('W_%d%d'%(min(i,j)+1,max(i,j)+1)))
Wtr=Wm.trace()
def tr(x,n): 
    x=sp.expand(x); return sum(x.coeff(e,k)*e**k for k in range(n+1))
h=sp.zeros(4,4)
for i in range(3):
    h[0,i+1]=h[i+1,0]=-4*e**3*Vi[i]-8*e**5*(Ri[i]+V*Vi[i])
    for j in range(3): h[i+1,j+1]=-4*e**4*(Wm[i,j]-sp.Rational(1,2)*(1 if i==j else 0)*Wtr)
h[0,0]=sp.expand(-4*e**2*V-8*e**4*V**2-sum(h[i+1,i+1] for i in range(3)))
eta=sp.diag(-1,1,1,1); Gu=eta+h; NO=8
Gd=eta.copy(); term=eta.copy()
for k in range(1,5):
    term=(-term*h*eta).applyfunc(lambda x: tr(x,NO)); Gd=(Gd+term).applyfunc(lambda x: tr(x,NO))
assert (Gd*Gu).applyfunc(lambda x: tr(x,NO))==sp.eye(4)
det=tr(Gu.det(method='berkowitz'),NO)            # = g = det g_{mu nu}
x=sp.Symbol('x'); ser=sp.series(sp.sqrt(1+x),x,0,5).removeO()
sq=tr(ser.subs(x,sp.expand(-det-1)),NO)          # sqrt(-g)
g=(sq*Gd).applyfunc(lambda x: tr(x,NO))
print('g00 =',sp.collect(tr(g[0,0],8),e)); print('g01 =',sp.collect(tr(g[0,1],7),e)); print('g11 =',sp.collect(tr(g[1,1],6),e)); print('g12 =',sp.collect(tr(g[1,2],6),e))
Q=sp.expand(-(g[0,0]+2*e*sum(g[0,i+1]*v[i] for i in range(3))+e**2*sum(g[i+1,j+1]*v[i]*v[j] for i in range(3) for j in range(3))))
Q=tr(Q,8)
def tmul(a,b,n):          # product truncated at eps^n (order by order, avoids huge intermediate expansions)
    ca=[a.coeff(e,k) for k in range(n+1)]; cb=[b.coeff(e,k) for k in range(n+1)]
    return sum(sp.expand(sum(ca[i]*cb[k-i] for i in range(k+1)))*e**k for k in range(n+1))
y=sp.expand(Q-1); L=0; p=sp.Integer(1)          # -sqrt(1+y) = -sum binom(1/2,k) y^k,  y = O(eps^2)
for k in range(5):
    L+=-sp.binomial(sp.Rational(1,2),k)*p; p=tmul(p,y,8)
L=sp.expand(L)                                   # -sqrt(Q), to be divided by eps^2
Lk={k: sp.expand(L.coeff(e,k+2)) for k in (-2,0,2,4,6)}
# invariant basis
dot=lambda a,b: sum(x*y for x,y in zip(a,b))
Wv=[sum(Wm[i,j]*v[j] for j in range(3)) for i in range(3)]; WV=[sum(Wm[i,j]*Vi[j] for j in range(3)) for i in range(3)]
S={'v2':(dot(v,v),2),'V':(V,2),'Vv':(dot(Vi,v),4),'ViVi':(dot(Vi,Vi),6),'Rv':(dot(Ri,v),6),'RiVi':(dot(Ri,Vi),8),
   'W':(Wtr,4),'Wvv':(dot(Wv,v),6),'WVv':(dot(WV,v),8),'WijWij':(sum(Wm[i,j]**2 for i in range(3) for j in range(3)),8)}
names=list(S)
def monos(w):
    out=[]
    def rec(i,rem,cur):
        if rem==0: out.append(tuple(cur)); return
        if i==len(names): return
        wi=S[names[i]][1]
        for p in range(rem//wi+1): rec(i+1,rem-p*wi,cur+[p])
    rec(0,w,[]); return out
syms=list(v)+list(Vi)+list(Ri)+[V]+sorted(set(Wm),key=str)
random.seed(1)
for k in (0,2,4,6):
    ms=monos(k+2); mexpr=[sp.Mul(*[S[n][0]**p for n,p in zip(names,m)]) for m in ms]
    pts=[{s_: sp.Integer(random.randint(-9,9)) for s_ in syms} for _ in range(len(ms)+8)]
    A=sp.Matrix([[me.subs(p) for me in mexpr] for p in pts]); b=sp.Matrix([Lk[k].subs(p) for p in pts])
    sol=next(iter(sp.linsolve((A,b),*sp.symbols('c0:%d'%len(ms)))))
    assert not any(c.free_symbols for c in sol), 'basis not independent'
    assert sp.expand(sum(c*me for c,me in zip(sol,mexpr))-Lk[k])==0
    res=sum(c*sp.Mul(*[sp.Symbol(n)**p for n,p in zip(names,m)]) for c,m in zip(sol,ms))
    print('L_a/m_a at eps^%d:'%k, res)
