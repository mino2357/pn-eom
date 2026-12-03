"""Extract the de Sitter (geodetic) precession of the lunar orbit.

(i)  100-yr runs, Newton vs 1PN from identical initial coordinates (no matching);
(ii) 100-yr runs where the Newtonian initial velocities are rescaled
     (EMB heliocentric velocity by 1+beta, Moon geocentric velocity by 1+alpha)
     so that the mean motions of the EMB around the Sun and of the Moon around the Earth
     equal those of the 1PN run for the same k.
Usage: python3 desitter.py out.npz
"""
import sys, time
import numpy as np
from multiprocessing import Pool
from scipy.integrate import solve_ivp
import simulate as S

T = 100 * 365.25
DT = 0.5
KS = [1, 10, 100, 1000]
fM_E = S.GM[2] / (S.GM[1] + S.GM[2])     # Earth = EMB - fM_E * r_rel
fE_M = S.GM[1] / (S.GM[1] + S.GM[2])     # Moon  = EMB + fE_M * r_rel


def y_init(alpha=0.0, beta=0.0):
    x, v = S.initial_state()
    vS = v[0]
    vb = (S.GM[1] * v[1] + S.GM[2] * v[2]) / (S.GM[1] + S.GM[2])
    vrel = (v[2] - v[1]) * (1 + alpha)
    vbh = (vb - vS) * (1 + beta)
    v = np.array([vS, vS + vbh - fM_E * vrel, vS + vbh + fE_M * vrel])
    v -= (S.GM[:, None] * v).sum(0) / S.GM.sum()
    return np.concatenate([x.ravel(), v.ravel()])


def integrate(args):
    c, alpha, beta = args
    te = np.arange(0.0, T + 1e-9, DT)
    sol = solve_ivp(S.rhs, (0, T), y_init(alpha, beta), method='DOP853', t_eval=te,
                    rtol=1e-13, atol=1e-16, args=(c,))
    assert sol.status == 0, sol.message
    return reduce(sol.t, sol.y)


def reduce(t, y):
    """Keep only what is needed: mean-motion longitudes and the Moon's osculating node / perigee."""
    x = y[:9].reshape(3, 3, -1); v = y[9:].reshape(3, 3, -1)
    rb = (S.GM[1] * x[1] + S.GM[2] * x[2]) / (S.GM[1] + S.GM[2]) - x[0]
    g = (x[2] - x[1]).T; gv = (v[2] - v[1]).T
    lamE = np.unwrap(np.arctan2(rb[1], rb[0]))
    lamM = np.unwrap(np.arctan2(g[:, 1], g[:, 0]))
    mu = S.GM[1] + S.GM[2]
    h = np.cross(g, gv)
    rn = np.linalg.norm(g, axis=1)
    ev = np.cross(gv, h) / mu - g / rn[:, None]
    node = np.cross([0, 0, 1.0], h)
    Om = np.unwrap(np.arctan2(node[:, 1], node[:, 0]))
    nn = node / np.linalg.norm(node, axis=1)[:, None]
    om = np.arctan2((np.cross(nn, ev) * h).sum(1) / np.linalg.norm(h, axis=1), (nn * ev).sum(1))
    return dict(t=t, lamE=lamE, lamM=lamM, Om=Om, varpi=np.unwrap(Om + om))


def mean_motions(r):
    tt = r['t']
    return np.array([np.polyfit(tt, r['lamE'], 1)[0], np.polyfit(tt, r['lamM'], 1)[0]])


if __name__ == '__main__':
    t0 = time.time()
    out = {}
    EPS = 1e-7
    with Pool(4) as pool:
        jobs = [(S.C / k, 0.0, 0.0) for k in KS]
        base = [(None, 0.0, 0.0), (None, EPS, 0.0), (None, 0.0, EPS)]
        res = pool.map(integrate, jobs + base)
    print(f'first batch {time.time()-t0:.0f}s', flush=True)
    pn = dict(zip(KS, res[:4])); N0, Na, Nb = res[4:]
    n0 = mean_motions(N0)
    J = np.column_stack([(mean_motions(Na) - n0) / EPS, (mean_motions(Nb) - n0) / EPS])   # d(nE,nM)/d(alpha,beta)
    print('Jacobian (relative):', J / n0[:, None], flush=True)
    target = {k: mean_motions(pn[k]) for k in KS}
    ab = {k: np.linalg.solve(J, target[k] - n0) for k in KS}
    matched = {}
    for it in range(3):
        with Pool(4) as pool:
            rr = pool.map(integrate, [(None, ab[k][0], ab[k][1]) for k in KS])
        for k, r in zip(KS, rr):
            matched[k] = r
            resid = mean_motions(r) - target[k]
            print(f'iter {it} k={k} alpha,beta={ab[k]} rel. mismatch nE,nM = {resid / target[k]}', flush=True)
            ab[k] = ab[k] - np.linalg.solve(J, resid)
        if max(np.abs((mean_motions(matched[k]) - target[k]) / target[k]).max() for k in KS[:3]) < 1e-12:
            break
    for name, r in [('N0', N0)] + [(f'pn{k}', pn[k]) for k in KS] + [(f'Nm{k}', matched[k]) for k in KS]:
        for q in ('t', 'lamE', 'lamM', 'Om', 'varpi'):
            out[f'{name}_{q}'] = r[q]
    out['ab'] = np.array([ab[k] for k in KS])
    np.savez_compressed(sys.argv[1], **out)
    print(f'done {time.time()-t0:.0f}s', flush=True)
