# Consistency check: varying the truncated action (action_pn3.py + matter_pn3.py) with respect to V_i at relative order c^-2
# must reproduce  Delta R_i = -4 pi G (V sigma_i - V_i sigma) - 2 d_k V d_i V_k - (3/2) d_t V d_i V   (2pn_derivation.md eq. (3.12))
# together with  Box V_i = -4 pi G sigma_i,  sigma_i = sum m v^i delta [1 + (v^2/2 - V)/c^2].
# Prediction (see fokker_3pn.md):  E_{V_i}[calL_8] = 32 d_t^2 V_i - 64 V Delta V_i + 64 V_i Delta V   on the solution.
import sympy as sp, pickle, sys
e=sp.symbols('epsilon'); crd='txyz'
d=pickle.load(open(sys.argv[1],'rb')); L8=d['L'].coeff(e,8); L6=d['L'].coeff(e,6)
def S(name,ders=''):
    ders=''.join(sorted(ders,key=crd.index)); return sp.Symbol(name+('_'+ders if ders else ''))
def split(s):
    n=str(s); 
    return (n.split('_')[0], n.split('_')[1]) if '_' in n else (n,'')
def Dtot(ex,mu):
    return sp.expand(sum(sp.diff(ex,s)*S(split(s)[0],split(s)[1]+crd[mu]) for s in ex.free_symbols))
def EL(Lag,field):
    r=sp.diff(Lag,S(field))
    for mu in range(4): r-=Dtot(sp.diff(Lag,S(field,crd[mu])),mu)
    return sp.expand(r)
lap=lambda f: sum(S(f,2*c) for c in 'xyz')
V=S('V'); X='xyz'
for i,c in enumerate(X):
    Vi='V'+c
    E6=EL(L6,Vi); assert sp.expand(E6+32*lap(Vi))==0
    E8=EL(L8,Vi)
    pred=32*S(Vi,'tt')-64*V*lap(Vi)+64*S(Vi)*lap('V')
    res=sp.expand(E8-pred)
    # substitute Delta R_i from (3.12) with -4 pi G sigma_i -> Delta V_i, -4 pi G sigma -> Delta V  (leading order)
    rhsR=V*lap(Vi)-S(Vi)*lap('V')-2*sum(S('V',k)*S('V'+k,c) for k in X)-sp.Rational(3,2)*S('V','t')*S('V',c)
    res=sp.expand(res.subs(S('R'+c,'zz'),rhsR-S('R'+c,'xx')-S('R'+c,'yy')))
    # harmonic gauge condition at leading order: d_t V + d_k V_k = 0, and its derivatives
    for dd in ('','x','y','z','t'):
        res=sp.expand(res.subs(S('V','t'+dd),-sum(S('V'+k,k+dd) for k in X)))
    print('component',c,': residual =',res)
# Both V_i and R_i enter only through h0i = -4 eps^3 [V_i + 2 eps^2 (R_i + V V_i)], hence the exact identity
#   E_{R_i}[calL_10] = 2 E_{V_i}[calL_8] - 4 V E_{V_i}[calL_6],   and   E_{R_i}[calL_8] = 2 E_{V_i}[calL_6] = -64 Delta V_i.
L10=d['L'].coeff(e,10)
for c in X:
    print('identity',c,':',sp.expand(EL(L10,'R'+c)-2*EL(L8,'V'+c)+4*V*EL(L6,'V'+c))==0, sp.expand(EL(L8,'R'+c)-2*EL(L6,'V'+c))==0)
# the R-quadratic part of calL_10 is -64 R_i Delta R_i up to a divergence:  E_R = -128 Delta R_i + (terms without d^2 R)
R2={S('R'+k,a+b):0 for k in X for a in X for b in X}
print('d^2 R part of E_R[calL_10] + 128 Delta R_i:',[sp.expand(EL(L10,'R'+c)-EL(L10,'R'+c).subs(R2)+128*lap('R'+c)) for c in X])
