"""Exact (rational) check of the G^2 three-body Lagrangian of g2tri.frm: Lorentz-boost invariance, eq. (13.2) of
docs/fokker_3pn.md, at a chosen order, done in FORM without any floating point.

Writes FORM substitution rules (elrules_<order>.h) that replace every scalar of the Lagrangian (dot products of the jet
vectors, r12, r13, r23, 1/S, ln S) by truncated Taylor series in t along an explicit world-line with integer jets, with
first-order perturbation parameters:
   f      the boost variation: Galilean (v_P -> v_P - f w) in the order-n Lagrangian, delta_1 (slot k of P gets
          f d^k/dt^k[(w.y_P) v_P]) in the order-(n-2) Lagrangian,
   g0..gK the Euler-Lagrange variation: slot k of particle Q gets g_k tau_Q.
Then EL(delta L).tau = sum_k (-1)^k k! [t^k f g_k](...) must vanish identically (elcheck.frm).
The world-line starts from a triangle with integer sides (9, 7, 4) so that all series have rational coefficients;
ln S(0) stays a symbol (lnS0).
Usage: python3 elcheck_rules.py K seed      (K = highest time derivative in the Lagrangians, 4 at 3PN)"""
import sys, random
from fractions import Fraction as Fr
K = int(sys.argv[1]); seed = int(sys.argv[2])
random.seed(seed)
TM = K                      # t-order needed
NJ = 2 * K + 8              # jet levels
Y0 = [(0, 0, 0), (-6, -6, -3), (-6, -2, -3)]
J = [[list(Y0[p])] + [[Fr(random.randint(-3, 3), random.randint(1, 3)) for _ in range(3)] for _ in range(NJ)] for p in range(3)]
J = [[[Fr(c) for c in v] for v in Jp] for Jp in J]
w = [Fr(random.randint(-3, 3), 2) for _ in range(3)]
tau = [[Fr(random.randint(-3, 3)) for _ in range(3)] for _ in range(3)]
fact = [1]
for i in range(1, 40): fact.append(fact[-1] * i)

# polynomials: dict (tdeg, fdeg, g) -> Fraction, g = -1 (none) or k
def padd(a, b, s=1):
    out = dict(a)
    for k, v in b.items(): out[k] = out.get(k, 0) + s * v
    return {k: v for k, v in out.items() if v != 0}
def pmul(a, b):
    out = {}
    for (t1, f1, g1), v1 in a.items():
        for (t2, f2, g2), v2 in b.items():
            t = t1 + t2; f = f1 + f2
            if t > TM or f > 1 or (g1 >= 0 and g2 >= 0): continue
            g = max(g1, g2); key = (t, f, g); out[key] = out.get(key, 0) + v1 * v2
    return {k: v for k, v in out.items() if v != 0}
def pscale(a, c): return {k: v * c for k, v in a.items() if v * c != 0}
def const(c): return {(0, 0, -1): Fr(c)} if c != 0 else {}
# vector series: list of 3 polynomials
def vadd(a, b, s=1): return [padd(a[i], b[i], s) for i in range(3)]
def vdot(a, b):
    out = {}
    for i in range(3): out = padd(out, pmul(a[i], b[i]))
    return out
def vscale(a, p): return [pmul(a[i], p) for i in range(3)]
def series_slot(p, n, order):
    """sum_m J_p[n+m] t^m/m!"""
    return [{(m, 0, -1): J[p][n + m][i] / fact[m] for m in range(order + 1) if J[p][n + m][i] != 0} for i in range(3)]
def taylor_shift(poly, k):
    """d^k/dt^k of a polynomial in t (other parameters untouched)"""
    out = {}
    for (t, f, g), v in poly.items():
        if t >= k: out[(t - k, f, g)] = out.get((t - k, f, g), 0) + v * fact[t] / fact[t - k]
    return out

def slots(variant):
    """slot vectors S[p][k] (k = 0..5) as series, with the g-perturbations (slot k of p gets g_k tau_p) and the
    f-perturbation of the variant.  delta_1 depends on the jet, so it is built from the g-perturbed slots:
    delta_1 J[n] = sum_k C(n,k) (w.J[k]) J[n-k+1]."""
    from math import comb
    S = [[series_slot(p, k, TM) for k in range(7)] for p in range(3)]
    for p in range(3):
        for k in range(K + 1):
            S[p][k] = vadd(S[p][k], [{(0, 0, k): tau[p][i]} if tau[p][i] != 0 else {} for i in range(3)])
    if variant == 'gal':
        for p in range(3): S[p][1] = vadd(S[p][1], [{(0, 1, -1): -w[i]} if w[i] != 0 else {} for i in range(3)])
    elif variant == 'd1':
        D = [[None] * 6 for _ in range(3)]
        for p in range(3):
            for n in range(6):
                acc = [{}, {}, {}]
                for k in range(n + 1):
                    wy = {}
                    for i in range(3): wy = padd(wy, pscale(S[p][k][i], w[i]))
                    acc = vadd(acc, [pscale(c, comb(n, k)) for c in vscale(S[p][n - k + 1], wy)])
                D[p][n] = acc
        for p in range(3):
            for n in range(6):
                S[p][n] = vadd(S[p][n], [{(t, 1, g): v for (t, f, g), v in D[p][n][i].items() if f == 0} for i in range(3)])
    return S

def series_fn(poly, coeffs):
    """sum_k coeffs[k] poly^k (poly without constant term)"""
    out = {}; pw = const(1)
    for c in coeffs:
        if c != 0: out = padd(out, pscale(pw, c))
        pw = pmul(pw, poly)
        if not pw: break
    return out
def binom_half(n, k):
    """binomial coefficient (n choose k) for rational n"""
    r = Fr(1)
    for i in range(k): r = r * (n - i) / (i + 1)
    return r

def form_poly(p):
    terms = []
    for (t, f, g), v in sorted(p.items()):
        mon = '*'.join(x for x in [('t^%d' % t if t else ''), ('f' if f else ''), ('g%d' % g if g >= 0 else '')] if x)
        terms.append('(%s)%s' % (v, ('*' + mon) if mon else ''))
    return '+'.join(terms) if terms else '0'

def rules(variant, out):
    S = slots(variant)
    vec = {}
    for p in range(3):
        for nm, k in (('v', 1), ('w', 2), ('j', 3), ('s', 4), ('z', 5)): vec[f'{nm}{p + 1}'] = S[p][k]
    vec['y12'] = vadd(S[0][0], S[1][0], -1); vec['y13'] = vadd(S[0][0], S[2][0], -1); vec['y23'] = vadd(S[1][0], S[2][0], -1)
    names = sorted(vec)
    lines = []
    for i, a in enumerate(names):
        for b in names[i:]:
            lines.append('id %s.%s = %s;' % (a, b, form_poly(vdot(vec[a], vec[b]))))
    # distances: r^2 = R0^2 (1 + delta)
    rs = {}
    for nm, R0 in (('r12', 9), ('r13', 7), ('r23', 4)):
        d2 = vdot(vec['y' + nm[1:]], vec['y' + nm[1:]])
        delta = pscale(padd(d2, const(-R0 * R0)), Fr(1, R0 * R0))
        rs[nm] = pscale(series_fn(delta, [binom_half(Fr(1, 2), k) for k in range(TM + 2)]), R0)
        inv = pscale(series_fn(delta, [binom_half(Fr(-1, 2), k) for k in range(TM + 2)]), Fr(1, R0))
        lines.append('id %s = %s;' % (nm, form_poly(rs[nm])))
        lines.append('id i%s = %s;' % (nm, form_poly(inv)))
    S0 = 20
    dS = padd(padd(padd(rs['r12'], rs['r13']), rs['r23']), const(-S0))
    x = pscale(dS, Fr(1, S0))
    lines.append('id iS = %s;' % form_poly(pscale(series_fn(x, [Fr((-1) ** k) for k in range(TM + 2)]), Fr(1, S0))))
    lines.append('id lnS = lnS0 + %s;' % form_poly(series_fn(x, [Fr(0)] + [Fr((-1) ** (k + 1), k) for k in range(1, TM + 2)])))
    open(out, 'w').write('\n'.join(lines) + '\n')

rules('gal', 'elrules_gal.h')
rules('d1', 'elrules_d1.h')
rules('none', 'elrules_none.h')
print('jets up to level', NJ, ' w =', w, ' tau =', tau)
