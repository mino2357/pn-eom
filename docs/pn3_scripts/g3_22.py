"""Assemble the 3PN terms of the O(G^3) sector m_a^2 m_b^2 from the sector files of feyn_g3.py and run the acceptance checks.
A result is printed as accepted only if every check passes:
  1 Laurent expansion: the double and simple poles of the sum of all diagrams vanish (each sector, each order)
  2 the finite coefficients are real rationals (asserted by feyn.rationalize)
  3 static term = 3/r^3 in every sector (value known from the 2PN Lagrangian)
  4 overlap: the v_a^2 terms from the sectors (va,aa) and (va,vb) agree; the same for v_b^2
  5 exchange symmetry a <-> b: sector (vb,ab) = sector (va,aa) with the particles exchanged; the cross terms are symmetric
  6 Lorentz-boost invariance of {3/r^3, 3PN terms} (generalized Euler-Lagrange expression of the variation vanishes)
Usage: python3 g3_22.py vaaa.pkl vbab.pkl vavb.pkl"""
import sys, pickle, sympy as sp, mpmath as mp
import feyn as F, g2
mp.mp.dps=140
load=lambda s: sp.sympify(s,locals={'D':g2.Dn})
va,vb,aa,ab=g2.A[1],g2.B[1],g2.A[2],g2.B[2]; dv=g2.dvec; Dn=g2.Dn
OK=[]
def report(name,ok,info=''):
    print(('PASS  ' if ok else 'FAIL  ')+name+('   '+info if info else ''),flush=True); OK.append(bool(ok))
def laurent(vals):
    """x_j = A/j^2 + B/j + F  (j = 1,2,3; A = P2/delta^2, B = P1/delta)  ->  (A, B, F)"""
    M=mp.matrix([[mp.mpf(1)/j**2,mp.mpf(1)/j,1] for j in (1,2,3)]); sol=mp.lu_solve(M,mp.matrix([[mp.mpc(str(v).replace('*I','j').replace(' ','')) if 'I' in str(v) else mp.mpf(str(v))] for v in vals]))
    return sol[0],sol[1],sol[2]
# self-test of the Laurent separation on a function with known expansion: Gamma(delta)^2 = 1/delta^2 - 2 gamma_E/delta + (2 gamma_E^2 + pi^2/6) + O(delta)
dl=mp.mpf(10)**-30; A_,B_,F_=laurent([mp.gamma(j*dl)**2 for j in (1,2,3)])
report('0  Laurent separation (self-test on Gamma(delta)^2)',abs(A_*dl**2-1)<1e-25 and abs(B_*dl+2*mp.euler)<1e-25 and abs(F_-(2*mp.euler**2+mp.pi**2/6))<1e-25)
def sector(fn):
    dat=pickle.load(open(fn,'rb')); delta=mp.mpf(sp.Rational(dat['delta']).p)/mp.mpf(sp.Rational(dat['delta']).q); out={}
    for order,parts in dat['result'].items():
        acc={}
        for name,terms in parts.items():
            for rest,vals in terms.items():
                old=acc.get(rest,[sp.Integer(0)]*3); acc[rest]=[o+sp.sympify(v) for o,v in zip(old,vals)]
        fin=(); pole=0
        for rest,vals in acc.items():
            A,B,Fv=laurent([sp.N(v,135) for v in vals])
            pole=max(pole,abs(A)*delta**2,abs(B)*delta)             # pole coefficients P2, P1
            fin+=((sp.Float(str(mp.re(Fv)),100)+sp.I*sp.Float(str(mp.im(Fv)),100),load(rest)),)
        out[order]=sp.expand(F.rationalize(fin))
        report(f'1  poles cancel, sector {dat["sector"]}, order w^{order}',pole<1e-20,f'(largest pole coefficient {float(pole):.1e})')
    return dat['sector'],out
secs=dict()
for fn in sys.argv[1:4]:
    s,o=sector(fn); secs[tuple(s)]=o
Sa,Sb,Sc=secs[('va','aa')],secs[('vb','ab')],secs[('va','vb')]
Dexp=sp.sqrt(sum(x*x for x in dv))
for k,S in secs.items():
    report(f'3  static term of sector {list(k)} is 3/r^3',sp.simplify(S[0]-3/Dn**3)==0,str(sp.factor(S[0])))
zero=lambda vs: {x:0 for v in vs for x in v}
swap={**{va[i]:vb[i] for i in range(3)},**{vb[i]:va[i] for i in range(3)},**{aa[i]:ab[i] for i in range(3)},**{ab[i]:aa[i] for i in range(3)},**{dv[i]:-dv[i] for i in range(3)}}
report('4  overlap of the v_a^2 terms (sectors va,aa and va,vb)',sp.expand(Sa[2].subs(zero([aa]))-Sc[2].subs(zero([vb])))==0)
report('4  overlap of the v_b^2 terms (sectors vb,ab and va,vb)',sp.expand(Sb[2].subs(zero([ab]))-Sc[2].subs(zero([va])))==0)
report('5  exchange symmetry: sector (vb,ab) = exchanged sector (va,aa)',sp.expand(Sb[2]-Sa[2].subs(swap,simultaneous=True))==0)
cross=sp.expand(Sc[2]-Sc[2].subs(zero([vb]))-Sc[2].subs(zero([va])))
report('5  exchange symmetry of the v_a v_b terms',sp.expand(cross-cross.subs(swap,simultaneous=True))==0)
L6=sp.expand(Sa[2]+Sb[2]+cross); L4=3/Dn**3
# invariant form
n=[x/Dn for x in dv]; dot=lambda x,y: sum(p*q for p,q in zip(x,y))
basis={'va2/r3':dot(va,va)/Dn**3,'va.vb/r3':dot(va,vb)/Dn**3,'vb2/r3':dot(vb,vb)/Dn**3,'(n.va)^2/r3':dot(n,va)**2/Dn**3,'(n.va)(n.vb)/r3':dot(n,va)*dot(n,vb)/Dn**3,
       '(n.vb)^2/r3':dot(n,vb)**2/Dn**3,'(n.aa)/r2':dot(n,aa)/Dn**2,'(n.ab)/r2':dot(n,ab)/Dn**2}
cs=sp.symbols('c0:%d'%len(basis)); ans=sum(c*b for c,b in zip(cs,basis.values()))
allsyms=list(dv)+list(va)+list(vb)+list(aa)+list(ab)
import random; random.seed(5); eqs=[]
for _ in range(14):
    pt={s_:sp.Rational(random.randint(-9,9),random.randint(1,7)) for s_ in allsyms}; pt[Dn]=Dexp.subs(pt)
    eqs.append((L6-ans).subs(pt))
sol=sp.solve(eqs[:10],cs,dict=True)
okfit=bool(sol) and all(sp.simplify(e.subs(sol[0]))==0 for e in eqs)
report('   invariant form: the result is a combination of the 8 rotation-invariant structures',okfit)
coef={k:sol[0][c] for k,c in zip(basis,cs)} if okfit else {}
# boost invariance
import boost_check as bc
import io, contextlib
buf=io.StringIO()
with contextlib.redirect_stdout(buf): bc.check('G^3 m_a^2 m_b^2',[sp.sympify(L4),L6])
lines=buf.getvalue().strip().splitlines(); print('\n'.join('      '+l for l in lines))
vals=[float(l.split('= ')[1].split()[0]) for l in lines]; gal=[float(l.split('alone: ')[1].rstrip(')')) for l in lines]
report('6  Lorentz-boost invariance through 3PN',all(v<1e-9*max(g,1) for v,g in zip(vals,gal)))
print()
if all(OK):
    print('ACCEPTED.  Coefficient of G^3 m_a^2 m_b^2 / c^6:'); [print(f'   {str(v):>8s}  {k}') for k,v in coef.items()]
    if len(sys.argv)>4: pickle.dump({'L4':str(L4),'L6':str(L6),'coef':{k:str(v) for k,v in coef.items()}},open(sys.argv[4],'wb'))
else: print('REJECTED: %d check(s) failed'%OK.count(False)); sys.exit(1)
