"""Checks of the G^2 three-body sector (m1 m2 m3) computed by form/g2tri.frm.

  python3 g2tri_check.py form/g2tri_10.out

1. 1PN and 2PN orders: the generalized Euler-Lagrange expressions agree with those of the G^2 m1 m2 m3 part of the
   N-body 2PN Lagrangian of docs/fokker_2pn.md (sims/three_body/fokker_L.py, an independent derivation by the
   reduction of the action to particle positions).
2. Lorentz-boost invariance (docs/fokker_3pn.md eq. (13.2)) at 1PN, 2PN, 3PN: delta_Gal L_2n + delta_1 L_2n-2 = dF/dt.
3. Infrared scale: the part of L_6 proportional to kap (ln S -> ln S + kap) is compared with the pole structure
   predicted in Sect. 19:  m1 m2 m3 (a1.a2 + a1.a3 + a2.a3)  (Euler-Lagrange expressions compared up to a factor).
Generic jets: J[n] = n-th time derivative of (y1, y2, y3), not on shell."""
import sys, os, re, numpy as np, jax, jax.numpy as jnp
from math import comb
jax.config.update('jax_enable_x64', True)
HERE = os.path.dirname(os.path.abspath(__file__))

def load_form(path):
    """{order: python source} from the FORM output 'L = +ep^k*( ... ) ...'"""
    txt = ''.join(open(path).read().split())
    out = {}
    for m in re.finditer(r'([+-])ep\^(\d+)\*\(', txt):
        k = int(m.group(2)); start = m.end(); depth = 1; i = start
        while depth:
            depth += {'(': 1, ')': -1}.get(txt[i], 0); i += 1
        body = txt[start:i - 1]
        if m.group(1) == '-': body = '-(' + body + ')'
        out[k] = out.get(k, '0') + '+(' + body + ')'
    return out

def to_py(src):
    s = re.sub(r'([A-Za-z]\w*)\.([A-Za-z]\w*)', r'dot(\1,\2)', src)
    s = s.replace('^', '**')
    return s

VECS = {'v': 1, 'w': 2, 'j': 3, 's': 4, 'z': 5}
def make_L(src, m=(1.0, 1.0, 1.0), kap=0.0, which=None):
    """L(J) with J of shape (T, 9); which = 'kap' keeps only the coefficient of kap (src must be linear in kap)"""
    code = compile(to_py(src), '<form>', 'eval')
    def L(J):
        env = {'dot': lambda a, b: jnp.dot(a, b), 'm1': m[0], 'm2': m[1], 'm3': m[2]}
        y = [J[0, 3 * p:3 * p + 3] for p in range(3)]
        env['y12'], env['y13'], env['y23'] = y[0] - y[1], y[0] - y[2], y[1] - y[2]
        env['r12'], env['r13'], env['r23'] = [jnp.sqrt(jnp.dot(d, d)) for d in (env['y12'], env['y13'], env['y23'])]
        S = env['r12'] + env['r13'] + env['r23']
        env['iS'] = 1 / S; env['lnS'] = jnp.log(S); env['kap'] = kap
        for nm, k in VECS.items():
            for p in range(3):
                env[f'{nm}{p + 1}'] = J[k, 3 * p:3 * p + 3] if k < J.shape[0] else jnp.zeros(3)
        return eval(code, env)
    if which == 'kap':
        return lambda J: jax.grad(lambda kk: make_L(src, m, kk)(J))(0.0)
    return L

def ELgen(L, K):
    """sum_n (-D)^n dL/dJ[n]"""
    def shift(J): return jnp.concatenate([J[1:], jnp.zeros((1, J.shape[1]))])
    def Dop(f): return lambda J: jax.jvp(f, (J,), (shift(J),))[1]
    def E(J):
        tot = 0
        for n in range(K + 1):
            f = (lambda n: lambda J: jax.grad(L)(J)[n])(n)
            for _ in range(n): f = Dop(f)
            tot = tot + (-1) ** n * f(J)
        return tot
    return E

def highest(src):
    return max([1] + [k for nm, k in VECS.items() if re.search(r'\b%s[123]\b' % nm, src)])

def fokker_sector(order):
    """G^2 m1 m2 m3 part of L_order (order = 1, 2) of fokker_L.py, as a function of J"""
    sys.path.insert(0, os.path.join(HERE, '../../sims/three_body'))
    from eom_ad import make
    fs = make(3)
    f = fs[order]
    def L(J):
        def Lm(mm, G): return f(J[0], J[1], J[2], mm, G)
        g2 = lambda mm: 0.5 * jax.grad(jax.grad(lambda G: Lm(mm, G)))(0.0)
        # coefficient of m1 m2 m3: third mixed derivative at m = 0 (L is a polynomial in the masses)
        d3 = jax.jacfwd(jax.jacfwd(jax.grad(g2)))(jnp.zeros(3))
        return d3[0, 1, 2]
    return L

def variation(Llo, Lhi, wv, T):
    def lam(J):
        dG = jnp.zeros_like(J).at[1].set(-jnp.tile(wv, 3))
        rows = []
        for n in range(T):
            r = jnp.zeros(9)
            for k in range(n + 1):
                if n - k + 1 < T:
                    r = r + comb(n, k) * jnp.concatenate([(wv @ J[k, 3 * p:3 * p + 3]) * J[n - k + 1, 3 * p:3 * p + 3] for p in range(3)])
            rows.append(r)
        d1 = jnp.stack(rows)
        out = jax.jvp(Lhi, (J,), (dG,))[1]
        if Llo is not None: out = out + jax.jvp(Llo, (J,), (d1,))[1]
        return out
    return lam

if __name__ == '__main__':
    src = load_form(sys.argv[1])
    print('orders present:', sorted(src), ' sizes:', {k: len(v) for k, v in src.items()})
    rng = np.random.default_rng(7)
    # 1. against fokker_L.py (1PN, 2PN)
    for k, n in ((2, 1), (4, 2)):
        if k not in src: continue
        K = max(highest(src[k]), 2)
        Lf = make_L(src[k], kap=0.37); Lr = fokker_sector(n)
        T = 2 * K + 2
        for trial in range(2):
            J = jnp.asarray(rng.normal(size=(T, 9))); J = J.at[0].set(J[0] * 1.5)
            E1 = jax.jit(ELgen(Lf, K))(J); E2 = jax.jit(ELgen(Lr, K))(J)
            print(f'eps^{k} vs fokker_L.py: max |E_FORM - E_ref| = {float(jnp.abs(E1 - E2).max()):.2e}   (size {float(jnp.abs(E2).max()):.2e})', flush=True)
    # 2. boost invariance
    wv = jnp.asarray(rng.normal(size=3))
    orders = [k for k in (2, 4, 6) if k in src]
    for i, k in enumerate(orders):
        hi = src[k]; lo = src[orders[i - 1]] if i > 0 else None
        K = max(highest(hi), highest(lo) if lo else 1) + 1
        T = 2 * K + 2
        Lhi = make_L(hi, kap=0.37); Llo = make_L(lo, kap=0.37) if lo else None
        J = jnp.asarray(rng.normal(size=(T, 9))); J = J.at[0].set(J[0] * 1.5)
        E = jax.jit(ELgen(variation(Llo, Lhi, wv, T), K))(J)
        E1 = jax.jit(ELgen(variation(None, Lhi, wv, T), K))(J)
        print(f'boost, eps^{k}: max |EL(delta L)| = {float(jnp.abs(E).max()):.2e}   (Galilean piece alone {float(jnp.abs(E1).max()):.2e})', flush=True)
    # 3. infrared scale
    if 6 in src and 'kap' in src[6]:
        K = highest(src[6]) ; T = 2 * K + 2
        Lk = make_L(src[6], which='kap')
        pred = lambda J: (jnp.dot(J[2, 0:3], J[2, 3:6]) + jnp.dot(J[2, 0:3], J[2, 6:9]) + jnp.dot(J[2, 3:6], J[2, 6:9]))
        for trial in range(2):
            J = jnp.asarray(rng.normal(size=(T, 9)))
            Ek = ELgen(Lk, K)(J); Ep = ELgen(pred, 2)(J)
            ratio = float(jnp.vdot(Ek, Ep) / jnp.vdot(Ep, Ep))
            print(f'kap part of eps^6: ratio to EL[a1.a2 + a1.a3 + a2.a3] = {ratio:.12f}, residual {float(jnp.abs(Ek - ratio * Ep).max()):.2e} (size {float(jnp.abs(Ek).max()):.2e})', flush=True)
