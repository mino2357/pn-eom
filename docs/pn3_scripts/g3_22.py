"""Assemble the 3PN terms of the O(G^3) sector m_a^2 m_b^2 from the sector files of feyn_g3.py and run the acceptance checks.
A result is printed as accepted only if every check passes:
  1 Laurent expansion: the double and simple poles of the sum of all diagrams vanish (each sector, each order)
  2 the finite coefficients are real (asserted by feyn.collect_real; they are not rational: pi^2 occurs)
  3 static term = 3/r^3 in every sector (value known from the 2PN Lagrangian)
  4 overlap: the v_a^2 terms from the sectors (va,aa) and (va,vb) agree; the same for v_b^2
  5 exchange symmetry a <-> b: sector (vb,ab) = sector (va,aa) with the particles exchanged; the cross terms are symmetric
  6 Lorentz-boost invariance of {3/r^3, 3PN terms} (generalized Euler-Lagrange expression of the variation vanishes)
Usage: python3 g3_22.py vaaa.pkl vbab.pkl vavb.pkl [out.json]   (the result is written only if every check passes)"""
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
        out[order]=sp.expand(F.collect_real(fin))
        report(f'1  poles cancel, sector {dat["sector"]}, order w^{order}',pole<1e-20,f'(largest pole coefficient {float(pole):.1e})')
    return dat['sector'],out
secs=dict()
for fn in sys.argv[1:4]:
    s,o=sector(fn); secs[tuple(s)]=o
Sa,Sb,Sc=secs[('va','aa')],secs[('vb','ab')],secs[('va','vb')]
Dexp=sp.sqrt(sum(x*x for x in dv))
import random; random.seed(11)
_syms=list(dv)+list(g2.A[1])+list(g2.B[1])+list(g2.A[2])+list(g2.B[2])
def small(ex,ref=None,tol=sp.Float(10)**-24):          # the finite parts are accurate to O(delta) = O(1e-30) times constants
    """the expression vanishes at 6 random points (relative to the size of ref)"""
    for _ in range(6):
        pt={s_:sp.Rational(random.randint(1,40),random.randint(7,23))*random.choice((-1,1)) for s_ in _syms}
        val=abs(sp.N(ex.subs(Dn,Dexp).subs(pt),50)); sc=abs(sp.N((ref if ref is not None else sp.Integer(1)).subs(Dn,Dexp).subs(pt),50))+1
        if val>tol*sc: return False
    return True
for k,S in secs.items():
    report(f'3  static term of sector {list(k)} is 3/r^3',small(S[0]-3/Dn**3),str(sp.N(S[0],12)))
zero=lambda vs: {x:0 for v in vs for x in v}
swap={**{va[i]:vb[i] for i in range(3)},**{vb[i]:va[i] for i in range(3)},**{aa[i]:ab[i] for i in range(3)},**{ab[i]:aa[i] for i in range(3)},**{dv[i]:-dv[i] for i in range(3)}}
report('4  overlap of the v_a^2 terms (sectors va,aa and va,vb)',small(Sa[2].subs(zero([aa]))-Sc[2].subs(zero([vb])),Sa[2]))
report('4  overlap of the v_b^2 terms (sectors vb,ab and va,vb)',small(Sb[2].subs(zero([ab]))-Sc[2].subs(zero([va])),Sb[2]))
report('5  exchange symmetry: sector (vb,ab) = exchanged sector (va,aa)',small(Sb[2]-Sa[2].subs(swap,simultaneous=True),Sb[2]))
cross=sp.expand(Sc[2]-Sc[2].subs(zero([vb]))-Sc[2].subs(zero([va])))
report('5  exchange symmetry of the v_a v_b terms',small(cross-cross.subs(swap,simultaneous=True),cross))
L6=sp.expand(Sa[2]+Sb[2]+cross); L4=3/Dn**3
# invariant form
n=[x/Dn for x in dv]; dot=lambda x,y: sum(p*q for p,q in zip(x,y))
basis={'va2/r3':dot(va,va)/Dn**3,'va.vb/r3':dot(va,vb)/Dn**3,'vb2/r3':dot(vb,vb)/Dn**3,'(n.va)^2/r3':dot(n,va)**2/Dn**3,'(n.va)(n.vb)/r3':dot(n,va)*dot(n,vb)/Dn**3,
       '(n.vb)^2/r3':dot(n,vb)**2/Dn**3,'(n.aa)/r2':dot(n,aa)/Dn**2,'(n.ab)/r2':dot(n,ab)/Dn**2}
# coefficients of the rotation-invariant structures, for display only (not an acceptance criterion): exact linear solve on points with
# rational |d|, then an integer relation x = p + q pi^2 by PSLQ
trip=[(1,2,2),(2,3,6),(4,4,7),(1,4,8),(2,6,9),(6,6,7),(3,4,12),(2,10,11),(8,9,12),(1,12,12),(2,5,14),(4,13,16)]
rows=[]; rhs=[]
for tr in trip:
    pt={s_:sp.Rational(random.randint(1,40),random.randint(7,23))*random.choice((-1,1)) for s_ in _syms}
    pt.update({dv[i]:sp.Integer(tr[i])*random.choice((-1,1)) for i in range(3)}); pt[Dn]=sp.sqrt(sum(t*t for t in tr))
    rows.append([b.subs(pt) for b in basis.values()]); rhs.append(sp.N(L6.subs(pt),60))
Mx=sp.Matrix(rows[:8]); cf=Mx.LUsolve(sp.Matrix(rhs[:8])); fit_err=max(abs(sp.N((sp.Matrix(rows[8:])*cf-sp.Matrix(rhs[8:]))[i],30)) for i in range(len(trip)-8))
print(f'      representation by the 8 rotation-invariant structures: residual on extra points {float(fit_err):.1e}')
coef={}
for k,c in zip(basis,cf):
    rel=mp.pslq([mp.mpf(str(sp.N(c,45))),mp.mpf(1),mp.pi**2],maxcoeff=10**5,maxsteps=10**5,tol=mp.mpf(10)**-22)
    coef[k]=(-sp.Rational(rel[1],rel[0])-sp.Rational(rel[2],rel[0])*sp.pi**2) if rel else sp.N(c,30)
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
    if len(sys.argv)>4:
        import json
        mono={str(k):str(sp.N(v,40)) for k,v in L6.as_coefficients_dict().items()}
        json.dump({'sector':'G^3 m_a^2 m_b^2','checks_passed':len(OK),'L4':str(L4),'L6_monomials':mono,'L6_invariant_form':{k:str(v) for k,v in coef.items()},
                   'symbols':'a1_i, b1_i: velocities; a2_i, b2_i: accelerations; d_i = y_a - y_b; D = |d|'},open(sys.argv[4],'w'),indent=1,sort_keys=True)
else: print('REJECTED: %d check(s) failed'%OK.count(False)); sys.exit(1)
