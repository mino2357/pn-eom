# Hadamard partie-finie integrals  Pf int d^3x F(r1,r2)  (r12=1), F rational in r1,r2
import sympy as sp, mpmath as mp
mp.mp.dps=40
r1,r2=sp.symbols('r1 r2',positive=True)
u=sp.symbols('u',positive=True)
S=r1+r2+1
mu1=(r2**2-r1**2-1)/(2*r1)      # n1.n12
mu2=(r2**2+1-r1**2)/(2*r2)      # n2.n12
n1n2=(r1**2+r2**2-1)/(2*r1*r2)  # n1.n2
def lam(ex,var):
    return sp.lambdify(var,sp.N(ex,60),'mpmath')
ATAIL=200
DEBUG=False
def _region(F):
    a,b=r1,r2
    f=sp.cancel(sp.together(F*2*sp.pi*r1*r2))
    fa=sp.apart(f,b)
    inner1=sp.integrate(fa,(b,1-a,1+a))   # a in (0,1/2)
    inner2=sp.integrate(fa,(b,a,a+1))     # a in (1/2,inf)
    ser=sp.expand(sp.series(inner1,a,0,1).removeO())
    sing=0; I1s=0; cm1=0
    for term in sp.Add.make_args(ser):
        c,p=term.as_coeff_exponent(a)
        if p.free_symbols: raise ValueError(term)
        if p<0:
            sing+=term
            if p==-1: cm1+=c
            else: I1s+=c*sp.Rational(1,2)**(p+1)/(p+1)
    if cm1!=0: I1s+=cm1*sp.log(sp.Rational(1,2))      # Pf with scale s=1
    A0=sp.Rational(1,16)
    hs=sp.expand(sp.series(inner1,a,0,40).removeO()-sing)
    I1=sp.N(sp.integrate(hs,(a,0,A0)),50)
    I1=mp.mpf(I1)+mp.quad(lam(inner1-sing,a),[A0,mp.mpf(1)/4,mp.mpf(1)/2])
    # tail: series in u=1/a
    tail_ser=sp.series(inner2.subs(a,1/u),u,0,16).removeO()
    I2=mp.quad(lam(inner2,a),[mp.mpf(1)/2,1,2,10,50,ATAIL])
    T=sp.integrate(sp.expand(tail_ser/u**2),(u,0,sp.Rational(1,ATAIL)))
    if DEBUG: print("parts",I1,sp.N(I1s),I2,sp.N(T),tail_ser)
    return I1+mp.mpf(sp.N(I1s,50))+I2+mp.mpf(sp.N(T,50)), cm1
def pf(F):
    """Pf int d^3x F over all space (r12=1)."""
    A,lA=_region(F)
    B,lB=_region(F.subs({r1:r2,r2:r1},simultaneous=True))
    return A+B,(lA,lB)
if __name__=='__main__':
    print(pf(mu1/(r1**3*r2)), -2*mp.pi)
    print(pf(1/(r1**2*r2**2))[0], mp.pi**3)
