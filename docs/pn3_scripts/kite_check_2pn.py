"""The two-loop integrals of the static O(G^3) term at 2PN (docs/fokker_2pn.md section 6),
   J(ab|ab) = int d^3x  d_i(1/r_a) d_j(1/r_b)  Delta^-1[ d_i(1/r_a) d_j(1/r_b) ],     J(ab|ba) = int d_i(1/r_a) d_j(1/r_b) Delta^-1[ d_i(1/r_b) d_j(1/r_a) ],
evaluated in momentum space with kite.py in d dimensions (potentials ktilde r^(2-d) <-> 4 pi/k^2) and continued to d = 3.
Known three-dimensional values (obtained before with the Fock function): J(ab|ab) = -4 pi/r^3,  J(ab|ba) = -2 pi/r^3.

Derivation (docs/fokker_3pn.md section 10): with p = k + k' conjugate to y_a - y_b and lines D1 = k^2, D2 = q^2, D3 = (k-p)^2, D4 = (q-p)^2,
D5 = (k-q)^2,
   J = -(4 pi)^4/(4 pi)^d * [ sum_terms c K(a) ] * r^(6-3d)/f(6-3d),   f(al) = 2^(al+d) pi^(d/2) Gamma((al+d)/2)/Gamma(-al/2),
with numerators  (ab|ab): (k.k')(q.q') = (p^2-D1-D3)(p^2-D2-D4)/4,   (ab|ba): (k.q')(q.k') = (D2+D3-D5-p^2)(D1+D4-D5-p^2)/4."""
import sympy as sp
from kite import kite, d
D=sp.symbols('D1:6'); p2=sp.Symbol('p2')
def reduce(N):
    """sum over monomials D^n p2^m of the numerator N:  coefficient * kite(1-n1,...,1-n5); all terms scale as (p^2)^(d-3)"""
    P=sp.Poly(sp.expand(N),*D,p2); tot=0
    for mon,c in P.terms():
        assert sum(mon[:5])+mon[5]==2
        tot+=c*kite(*[1-n for n in mon[:5]])
    return tot
f=lambda al: 2**(al+d)*sp.pi**(d/2)*sp.gamma((al+d)/2)/sp.gamma(-al/2)
pref=-(4*sp.pi)**4/(4*sp.pi)**d/f(6-3*d)
Nabab=(p2-D[0]-D[2])*(p2-D[1]-D[3])/4
Nabba=(D[1]+D[2]-D[4]-p2)*(D[0]+D[3]-D[4]-p2)/4
for name,N,expect in (('J(ab|ab)',Nabab,-4*sp.pi),('J(ab|ba)',Nabba,-2*sp.pi)):
    val=pref*reduce(N)
    num=sp.N(val.subs(d,3+sp.Rational(1,10**30)),80)
    print(f'{name} * r^3 at d = 3 + 1e-30: {sp.N(num,32)}   expected {sp.N(expect,32)}   difference {sp.N(num-expect,3)}')
