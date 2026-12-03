import sympy as sp, itertools, sys
r1,r2,r12=sp.symbols('r1 r2 r12',positive=True)
S=r1+r2+r12
def lap(f):
    f1=sp.diff(f,r1); f2=sp.diff(f,r2)
    c=(r1**2+r2**2-r12**2)/(2*r1*r2)
    return sp.diff(f,r1,2)+2*f1/r1+sp.diff(f,r2,2)+2*f2/r2+2*sp.diff(f,r1,r2)*c
def try_solve(src, deg, logs, extra_den=()):
    # ansatz: sum over L in logs of P_L(r1,r2,r12)/den, P_L homogeneous of degree deg+dden
    dens=[1]+list(extra_den)
    coeffs=[]; K=0
    for L in logs:
        for den in dens:
            dd=sp.Poly(den,r1,r2,r12).total_degree() if den!=1 else 0
            d=deg+dd
            if d<0: continue
            for a in range(d+1):
                for b in range(d+1-a):
                    c_=d-a-b
                    s=sp.Symbol('c%d'%len(coeffs)); coeffs.append(s)
                    K+=s*r1**a*r2**b*r12**c_*L/den
    res=sp.together(lap(K)-src)
    num=sp.expand(sp.numer(res))
    Ls=[sp.Symbol('L%d'%i) for i in range(len(logs))]
    rep={}
    for L,Ls_ in zip(logs,Ls):
        if L!=1: rep[L]=Ls_
    num=sp.expand(num.subs(rep))
    gens=[r1,r2,r12]+[Ls[i] for i,L in enumerate(logs) if L!=1]
    eqs=sp.Poly(num,*gens).coeffs()
    sol=sp.solve(eqs,coeffs,dict=True)
    if not sol: return None
    Kf=K.subs(sol[0]).subs({c:0 for c in coeffs})
    return sp.factor(Kf), sp.simplify(lap(Kf)-src)
g=sp.log(S)
logs=[1,g,sp.log(r1),sp.log(r2),sp.log(r12)]
tests={'g/r1':(g/r1, 1, [r1,r1*r2]), '1/(r1^2 r2)':(1/(r1**2*r2), 0, [r1,r2,r1*r2]),
       'g/r1 alt':(g/r1,1,[r1,r2,r1*r2,S])}
for name,(src,deg,den) in tests.items():
    out=try_solve(src,deg,logs,den)
    print(name,'->',out,flush=True)
