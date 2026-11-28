"""Reference values for the Rust tests (pn/testdata/pn3_reference.txt): accelerations and energies from pn3.py
(JAX automatic differentiation of the Fokker Lagrangian) and from the two-body transcription lrr339.py.
  python3 make_reference.py > ../../pn/testdata/pn3_reference.txt"""
import sys, os, numpy as np, jax.numpy as jnp
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../two_body'))
from pn3 import system
import lrr339
rng = np.random.default_rng(20261129)
f = lambda a: ' '.join('%.17e' % x for x in np.asarray(a, dtype=float).ravel())
pts = []
for i in range(6):
    m = rng.uniform(0.5, 5.0, 3); y = rng.uniform(-3, 3, 9); v = rng.uniform(-1, 1, 9)
    pts.append((m, y, v))
# the Pythagorean configuration with nonzero velocities, and a close pair (bodies 1, 2 at distance 1e-3)
pts.append((np.array([3., 4, 5]), np.array([1., 3, 0, -2, -1, 0, 1, -1, 0]), rng.uniform(-1, 1, 9)))
y = np.array([1., 3, 0, -2, -1, 0, -2 + 6e-4, -1 + 8e-4, 0]); v = np.concatenate([rng.uniform(-1, 1, 3), [30., -40, 0], [-24., 32, 0]])
pts.append((np.array([3., 4, 5]), y, v))
for m, y, v in pts:
    acc, energy = system(3, list(m))
    Y, V = jnp.asarray(y), jnp.asarray(v)
    a0 = np.asarray(acc(Y, V, 0.0, 0)); a01 = np.asarray(acc(Y, V, 1.0, 1)); a012 = np.asarray(acc(Y, V, 1.0, 2))
    # energy at e = 0, and the coefficients of e^2, e^4 from e = 1 and e = sqrt(2) (E is a polynomial in e^2)
    E0 = float(energy(Y, V, 0.0)); E1 = float(energy(Y, V, 1.0)); E2 = float(energy(Y, V, np.sqrt(2.0)))
    c4 = ((E2 - E0) - 2 * (E1 - E0)) / 2; c2 = (E1 - E0) - c4
    print('point3'); print('m', f(m)); print('y', f(y)); print('v', f(v))
    print('a0', f(a0)); print('a1', f(a01 - a0)); print('a2', f(a012 - a01)); print('E', f([E0, c2, c4]))
for i in range(4):
    m = rng.uniform(0.5, 5.0, 2); y = rng.uniform(-3, 3, 6); v = rng.uniform(-1, 1, 6); rp0 = rng.uniform(0.5, 2.0)
    A = [np.concatenate([lrr339.acc1(y[:3], y[3:], v[:3], v[3:], m[0], m[1], 1.0, 1.0, k, rp0), lrr339.acc1(y[3:], y[:3], v[3:], v[:3], m[1], m[0], 1.0, 1.0, k, rp0)]) for k in range(4)]
    E = [lrr339.energy(y[:3], y[3:], v[:3], v[3:], m[0], m[1], 1.0, 1.0, k, rp0) for k in range(4)]
    print('point2'); print('m', f(m)); print('y', f(y)); print('v', f(v)); print('rp0', f([rp0]))
    for k in (1, 2, 3): print(f'a{k}', f(A[k] - A[k - 1]))
    print('E', f([E[k] - E[k - 1] for k in (1, 2, 3)]))
