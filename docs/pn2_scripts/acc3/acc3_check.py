"""Numerical check of the FORM result acc3_F.out (a_1.DV as a polynomial in ep = 1/c) against the accelerations of
sims/three_body/pn3.py (automatic differentiation of the Lagrangian, order reduction done numerically).
  python3 acc3_check.py        (run in docs/pn2_scripts/acc3)"""
import re, sys, os, random
from fractions import Fraction as Fr
try:
    import numpy as np          # only needed for the numerical check itself
except ImportError:
    np = None
HERE = os.path.dirname(os.path.abspath(__file__))

def parse(path=os.path.join(HERE, 'acc3_F.out')):
    """list of (Fraction coefficient, {factor: power}); factor = symbol name or 'a.b' dot product"""
    txt = ''.join(open(path).read().split()).rstrip(';')
    terms = re.findall(r'[+-]?(?:[^+-]|(?<=\^)-)+', txt)        # a '-' right after '^' belongs to an exponent
    out = []
    for t in terms:
        sign = -1 if t.startswith('-') else 1
        t = t.lstrip('+-')
        c = Fr(sign); f = {}
        for fac in t.split('*'):
            m = re.fullmatch(r'(\d+)(?:/(\d+))?', fac)
            if m:
                c *= Fr(int(m.group(1)), int(m.group(2) or 1)); continue
            m = re.fullmatch(r'([A-Za-z]\w*(?:\.[A-Za-z]\w*)?)(?:\^(-?\d+))?', fac)
            assert m, (fac, t)
            f[m.group(1)] = f.get(m.group(1), 0) + int(m.group(2) or 1)
        out.append((c, f))
    return out

def evaluate(terms, vals, vecs, order):
    """sum of the terms with ep^order, as a function of DV (returns the 3 components)"""
    res = np.zeros(3)
    for c, f in terms:
        if f.get('ep', 0) != order: continue
        x = float(c); dv = None
        for k, p in f.items():
            if k == 'ep': continue
            if '.' in k:
                a, b = k.split('.')
                if 'DV' in (a, b):
                    assert p == 1 and dv is None
                    dv = vecs[b if a == 'DV' else a]
                else:
                    x *= float(np.dot(vecs[a], vecs[b])) ** p
            else:
                x *= vals[k] ** p
        assert dv is not None
        res += x * dv
    return res

if __name__ == '__main__':
    sys.path.insert(0, os.path.join(HERE, '../../../sims/three_body'))
    import pn3, jax.numpy as jnp
    terms = parse()
    print('terms:', len(terms), ' by order:', {o: sum(1 for c, f in terms if f.get('ep', 0) == o) for o in (0, 2, 4)})
    rng = np.random.default_rng(3)
    worst = {0: 0.0, 2: 0.0, 4: 0.0}
    for trial in range(6):
        m = [3.0, 4.0, 5.0] if trial == 0 else list(rng.uniform(0.5, 3.0, 3))
        y = rng.normal(size=(3, 3)) * 1.5; v = rng.normal(size=(3, 3))
        acc, _ = pn3.system(3, m)
        ref = [np.array(acc(jnp.asarray(y.ravel()), jnp.asarray(v.ravel()), 1.0, o)).reshape(3, 3) for o in (0, 1, 2)]
        refs = {0: ref[0][0], 2: ref[1][0] - ref[0][0], 4: ref[2][0] - ref[1][0]}
        r = lambda a, b: float(np.linalg.norm(y[a] - y[b]))
        vals = {'m1': m[0], 'm2': m[1], 'm3': m[2], 'r12': r(0, 1), 'r13': r(0, 2), 'r23': r(1, 2)}
        vals['S'] = vals['r12'] + vals['r13'] + vals['r23']
        vecs = {'y12': y[0] - y[1], 'y13': y[0] - y[2], 'v1': v[0], 'v2': v[1], 'v3': v[2]}
        for o in (0, 2, 4):
            got = evaluate(terms, vals, vecs, o)
            worst[o] = max(worst[o], float(np.abs(got - refs[o]).max() / np.abs(refs[o]).max()))
    for o, name in ((0, 'Newton'), (2, '1PN'), (4, '2PN')):
        print(f'{name}: largest relative difference from pn3.py over 6 random configurations = {worst[o]:.2e}')
    ok = all(w < 1e-9 for w in worst.values())
    print('PASS' if ok else 'FAIL')
    raise SystemExit(0 if ok else 1)
