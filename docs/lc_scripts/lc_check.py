"""Symbolic checks of the formulas of docs/lc_regularization.md (sympy; exact algebra, no floating point in part 1).

  python3 docs/lc_scripts/lc_check.py

1. Levi-Civita regularization.  With r = u^2 (complex), dt = |u|^2 ds and
       u'' = (h/2) u + (|u|^2/2) conj(u) P,     h' = 2 Re(conj(u u') P),
   where h = |v|^2/2 - M/|r| and v = dr/dt = 2 u u'/|u|^2, the relative motion obeys
       d^2 r/dt^2 = -M r/|r|^3 + P,             dh/dt = Re(conj(v) P).
   Checked identically in the real and imaginary parts of u, u', P (polynomial identities after clearing |u|^2).

2. Einstein-Infeld-Hoffmann accelerations.  From the 1PN N-body Lagrangian (harmonic gauge)
       L = sum m v^2/2 + sum_{a<b} m_a m_b/r_ab
           + eps { sum m_a v_a^4/8 + sum_{a<b} (m_a m_b/r_ab) [3/2 (v_a^2 + v_b^2) - 7/2 v_a.v_b - 1/2 (n_ab.v_a)(n_ab.v_b)]
                   - 1/2 sum_a sum_{b != a} sum_{c != a} m_a m_b m_c/(r_ab r_ac) },         eps = 1/c^2,  G = 1,
   the Euler-Lagrange equations, solved for the accelerations to first order in eps (the accelerations inside the
   eps terms replaced by the Newtonian ones), give the formula coded in sims/three_body/pyth_lc.rs (eih_1pn).
   The derivation is done symbolically for three bodies in the plane; the difference from the formula is evaluated
   with 40-digit arithmetic at random points (the expressions are too large to simplify symbolically in a short time).

3. Time derivative moved into the state (fix_time): if X(s; p) and t(s; p) depend on a parameter p, the derivative of
   the state at a fixed time is dX/dp|_t = dX/dp|_s - (dt/dp|_s) dX/dt.  Checked on a generic Taylor expansion."""
import sympy as sp, random

ok = True
def report(name, good, detail=''):
    global ok
    ok &= bool(good)
    print(('PASS  ' if good else 'FAIL  ') + name + ('  ' + detail if detail else ''))

# ---------- 1. Levi-Civita ----------
a, b, ap, bp, Px, Py, M = sp.symbols('a b ap bp Px Py M', real=True)      # u = a + i b, u' = ap + i bp
u = a + sp.I * b; up = ap + sp.I * bp; P = Px + sp.I * Py
rho = a**2 + b**2
r = sp.expand(u**2)
v = 2 * u * up / rho                                   # dr/dt = (dr/ds)/rho
h = (sp.re(v)**2 + sp.im(v)**2) / 2 - M / rho          # |r| = rho
upp = (h / 2) * u + (rho / 2) * sp.conjugate(u) * P    # claimed u''
# d/ds of a function of (u, u') along the flow
def dds(f):
    return (sp.diff(f, a) * ap + sp.diff(f, b) * bp
            + sp.diff(f, ap) * sp.re(upp) + sp.diff(f, bp) * sp.im(upp))
acc = dds(v) / rho                                     # d^2 r/dt^2
target = -M * r / rho**3 + P
res = sp.simplify(sp.expand(sp.re(acc - target))), sp.simplify(sp.expand(sp.im(acc - target)))
report('LC: d^2r/dt^2 = -M r/|r|^3 + P', res[0] == 0 and res[1] == 0)
hp_claim = 2 * sp.re(sp.conjugate(u * up) * P)
report("LC: h' = 2 Re(conj(u u') P)", sp.simplify(sp.expand(dds(h) - hp_claim)) == 0)
report('LC: dh/dt = Re(conj(v) P)', sp.simplify(sp.expand(hp_claim / rho - sp.re(sp.conjugate(v) * P))) == 0)
report('LC: r.v = 2 Re(conj(u) u\'), r x v = 2 Im(conj(u) u\')',
       sp.simplify(sp.re(sp.conjugate(r) * v) - 2 * sp.re(sp.conjugate(u) * up)) == 0
       and sp.simplify(sp.im(sp.conjugate(r) * v) - 2 * sp.im(sp.conjugate(u) * up)) == 0)

# ---------- 2. EIH from the Lagrangian ----------
eps = sp.Symbol('eps')
m = sp.symbols('m1:4', positive=True)
X = [sp.Matrix(sp.symbols(f'x{k} y{k}', real=True)) for k in (1, 2, 3)]
V = [sp.Matrix(sp.symbols(f'vx{k} vy{k}', real=True)) for k in (1, 2, 3)]
rr = lambda i, j: sp.sqrt((X[i] - X[j]).dot(X[i] - X[j]))
nn = lambda i, j: (X[i] - X[j]) / rr(i, j)
L0 = sum(m[i] * V[i].dot(V[i]) / 2 for i in range(3)) + sum(m[i] * m[j] / rr(i, j) for i in range(3) for j in range(i + 1, 3))
L1 = sum(m[i] * V[i].dot(V[i])**2 / 8 for i in range(3))
for i in range(3):
    for j in range(i + 1, 3):
        L1 += m[i] * m[j] / rr(i, j) * (sp.Rational(3, 2) * (V[i].dot(V[i]) + V[j].dot(V[j])) - sp.Rational(7, 2) * V[i].dot(V[j])
                                        - sp.Rational(1, 2) * nn(i, j).dot(V[i]) * nn(i, j).dot(V[j]))
for i in range(3):
    for j in range(3):
        for k in range(3):
            if j != i and k != i:
                L1 -= sp.Rational(1, 2) * m[i] * m[j] * m[k] / (rr(i, j) * rr(i, k))
aN = [sum((-m[j] * (X[i] - X[j]) / rr(i, j)**3 for j in range(3) if j != i), sp.zeros(2, 1)) for i in range(3)]
qs = [c for k in range(3) for c in X[k]]; vs = [c for k in range(3) for c in V[k]]; aNs = [c for k in range(3) for c in aN[k]]
def ddt_newton(f):
    """total time derivative with the Newtonian accelerations (enough at this order)"""
    return sum(sp.diff(f, q) * w for q, w in zip(qs, vs)) + sum(sp.diff(f, w) * acc_ for w, acc_ in zip(vs, aNs))
# m_a a_a = dL0/dx_a + eps [ dL1/dx_a - d/dt (dL1/dv_a) ]  =>  a_a = aN + eps a1
a1_lagr = []
for i in range(3):
    for c in range(2):
        a1_lagr.append((sp.diff(L1, X[i][c]) - ddt_newton(sp.diff(L1, V[i][c]))) / m[i])
def eih(i):
    out = sp.zeros(2, 1)
    for j in range(3):
        if j == i: continue
        k = 3 - i - j
        w = m[j] / rr(i, j)**2
        nv = nn(i, j).dot(V[j])
        br = (-V[i].dot(V[i]) - 2 * V[j].dot(V[j]) + 4 * V[i].dot(V[j]) + sp.Rational(3, 2) * nv**2 + 5 * m[i] / rr(i, j) + 4 * m[j] / rr(i, j)
              + m[k] * (4 / rr(i, k) + 1 / rr(j, k) - rr(i, j) / (2 * rr(j, k)**2) * nn(i, j).dot(nn(j, k))))
        out += w * (br * nn(i, j) + nn(i, j).dot(4 * V[i] - 3 * V[j]) * (V[i] - V[j])) - sp.Rational(7, 2) * m[j] * m[k] / (rr(i, j) * rr(j, k)**2) * nn(j, k)
    return out
a1_form = [c for i in range(3) for c in eih(i)]
random.seed(4)
worst = sp.Float(0)
for trial in range(5):
    sub = {s_: sp.Rational(random.randint(-900, 900), 300) for s_ in qs + vs}
    sub.update({m[0]: 3, m[1]: 4, m[2]: 5} if trial == 0 else {mm: sp.Rational(random.randint(1, 9), random.randint(1, 4)) for mm in m})
    for f, g in zip(a1_lagr, a1_form):
        d = sp.N((f - g).subs(sub), 40); sc = sp.N(g.subs(sub), 40)
        worst = max(worst, abs(d) / max(abs(sc), sp.Float(1e-30)))
report('EIH formula = Euler-Lagrange equations of the 1PN Lagrangian (5 random points, 40 digits)', worst < sp.Float('1e-34'),
       f'largest relative difference {sp.N(worst, 3)}')

# ---------- 3. derivative at fixed time ----------
s_, p, t0, t1, tp = sp.symbols('s p t0 t1 tp')          # t(s; p) = t0 + t1 (s - s0) + tp p + ...
c0, c1, cp = sp.symbols('c0 c1 cp')                     # X(s; p) = c0 + c1 (s - s0) + cp p + ...
ds = sp.Symbol('ds')
t_of = t0 + t1 * ds + tp * p; X_of = c0 + c1 * ds + cp * p
# fixed time t0: ds(p) = -tp p / t1; X at fixed time = X_of(ds(p), p); derivative in p
Xfix = X_of.subs(ds, -tp * p / t1)
lhs = sp.diff(Xfix, p)
rhs = cp - tp * (c1 / t1)                               # dX/dp|_s - dt/dp|_s * dX/dt,  dX/dt = (dX/ds)/(dt/ds)
report('derivative at fixed time: dX/dp|_t = dX/dp|_s - (dt/dp|_s) dX/dt', sp.simplify(lhs - rhs) == 0)

print('ALL PASS' if ok else 'SOME CHECK FAILED')
raise SystemExit(0 if ok else 1)
