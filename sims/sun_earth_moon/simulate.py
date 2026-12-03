"""Sun-Earth-Moon: Newtonian vs 1PN (EIH) with reduced speed of light c' = c/k.

Units: AU, day.  Frame: ecliptic & equinox J2000, barycentric.
EOM: EIH equations = docs/2pn_derivation.md eq. (6.3) = Portegies Zwart et al. (2022) eq. (4).
Output: results.npz (positions sampled every DT days for every k, plus Newton).
"""
import numpy as np
from scipy.integrate import solve_ivp

AU = 1.495978707e11
DAY = 86400.0
GM_SI = {'sun': 1.32712440041e20, 'earth': 3.986004418e14, 'moon': 4.9028000661e12}
GM = np.array([GM_SI['sun'], GM_SI['earth'], GM_SI['moon']]) * DAY**2 / AU**3   # AU^3/day^2
C = 299792458.0 * DAY / AU                                                        # AU/day
NAMES = ['Sun', 'Earth', 'Moon']
YEARS = 10.0
T_END = YEARS * 365.25
DT = 0.05
K_LIST = [1, 10, 100, 1000, 10000, 100000]
R_EARTH, R_MOON = 6378.137e3 / AU, 1737.4e3 / AU


def kepler_to_state(mu, a, e, inc, Om, om, M):
    """Classical elements (angles in rad) -> position, velocity (two-body)."""
    E = M
    for _ in range(50):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    p = a * (1 - e**2)
    r = p / (1 + e * np.cos(nu))
    r_pf = np.array([r * np.cos(nu), r * np.sin(nu), 0.0])
    v_pf = np.sqrt(mu / p) * np.array([-np.sin(nu), e + np.cos(nu), 0.0])
    cO, sO, ci, si, co, so = np.cos(Om), np.sin(Om), np.cos(inc), np.sin(inc), np.cos(om), np.sin(om)
    Rm = np.array([[cO * co - sO * so * ci, -cO * so - sO * co * ci, sO * si],
                   [sO * co + cO * so * ci, -sO * so + cO * co * ci, -cO * si],
                   [so * si, co * si, ci]])
    return Rm @ r_pf, Rm @ v_pf


def initial_state():
    d = np.radians
    # Earth-Moon barycenter, J2000 mean elements (Standish, JPL "Approximate Positions of the Planets")
    L, varpi, Om = 100.46457166, 102.93768193, 0.0
    r_b, v_b = kepler_to_state(GM.sum(), 1.00000261, 0.01671123, d(-0.00001531), d(Om), d(varpi - Om), d(L - varpi))
    # Moon relative to Earth, J2000 mean elements (Meeus, Astronomical Algorithms ch. 47)
    a_m = 384399e3 / AU
    Om_m, varpi_m, L_m = 125.0445479, 83.3532465, 218.3164477
    r_m, v_m = kepler_to_state(GM[1] + GM[2], a_m, 0.0549, d(5.145), d(Om_m), d(varpi_m - Om_m), d(L_m - varpi_m))
    fE, fM = GM[2] / (GM[1] + GM[2]), GM[1] / (GM[1] + GM[2])
    x = np.array([[0, 0, 0], r_b - fE * r_m, r_b + fM * r_m], float)
    v = np.array([[0, 0, 0], v_b - fE * v_m, v_b + fM * v_m], float)
    x -= (GM[:, None] * x).sum(0) / GM.sum()          # barycentric
    v -= (GM[:, None] * v).sum(0) / GM.sum()
    return x, v


def acc_newton(x):
    a = np.zeros_like(x)
    for i in range(3):
        for j in range(3):
            if i != j:
                rij = x[i] - x[j]
                a[i] -= GM[j] * rij / np.linalg.norm(rij)**3
    return a


def acc_eih(x, v, c):
    """EIH 1PN acceleration (eq. (4) of Portegies Zwart et al. 2022)."""
    N = 3
    a = np.zeros_like(x)
    aN = acc_newton(x)
    r = {(i, j): np.linalg.norm(x[i] - x[j]) for i in range(N) for j in range(N) if i != j}
    for i in range(N):
        for j in range(N):
            if i == j:
                continue
            rij = x[i] - x[j]; R = r[i, j]; n = rij / R
            a[i] -= GM[j] * rij / R**3
            br = 4 * GM[j] / R + 5 * GM[i] / R
            for k in range(N):
                if k in (i, j):
                    continue
                rjk = x[j] - x[k]
                br += 4 * GM[k] / r[i, k] + GM[k] / r[j, k] - 0.5 * GM[k] / r[j, k]**3 * (rij @ rjk)
            br += -v[i] @ v[i] + 4 * v[i] @ v[j] - 2 * v[j] @ v[j] + 1.5 * (v[j] @ n)**2
            a[i] += GM[j] / (c**2 * R**3) * rij * br
            s = np.zeros(3)
            for k in range(N):
                if k in (i, j):
                    continue
                rjk = x[j] - x[k]
                s += GM[k] / r[j, k]**3 * rjk
            a[i] += -3.5 / c**2 * GM[j] / R * s
            a[i] += GM[j] / (c**2 * R**3) * (rij @ (4 * v[i] - 3 * v[j])) * (v[i] - v[j])
    return a


def rhs(t, y, c):
    x = y[:9].reshape(3, 3); v = y[9:].reshape(3, 3)
    a = acc_newton(x) if c is None else acc_eih(x, v, c)
    return np.concatenate([v.ravel(), a.ravel()])


def ev_collide(t, y, c):
    x = y[:9].reshape(3, 3)
    return np.linalg.norm(x[1] - x[2]) - (R_EARTH + R_MOON)
ev_collide.terminal = True


def ev_escape(t, y, c):
    x = y[:9].reshape(3, 3)
    return 50.0 - max(np.linalg.norm(x[1] - x[0]), np.linalg.norm(x[2] - x[0]))
ev_escape.terminal = True


def ev_sun(t, y, c):
    x = y[:9].reshape(3, 3)
    return min(np.linalg.norm(x[1] - x[0]), np.linalg.norm(x[2] - x[0])) - 0.00465   # solar radius
ev_sun.terminal = True


def run(c, rtol=1e-13, wall_limit=90.0, chunk=10.0):
    """Integrate in chunks so that a run whose step size collapses can be stopped (wall-clock limit)."""
    import time
    x0, v0 = initial_state()
    y = np.concatenate([x0.ravel(), v0.ravel()])
    ts, ys = [np.array([0.0])], [y[:, None]]
    t, t_start, reason = 0.0, time.time(), 'completed'
    while t < T_END - 1e-9:
        t1 = min(t + chunk, T_END)
        grid = np.arange(0.0, T_END + 1e-9, DT)
        t_eval = grid[(grid > t + 1e-9) & (grid < t1 - 1e-9)]
        t_eval = np.append(t_eval, t1)
        sol = solve_ivp(rhs, (t, t1), y, method='DOP853', t_eval=t_eval, rtol=rtol, atol=1e-16,
                        args=(c,), events=[ev_collide, ev_escape, ev_sun])
        ts.append(sol.t); ys.append(sol.y)
        if sol.status != 0:
            reason = ('collision Earth-Moon' if len(sol.t_events[0]) else
                      'escape (>50 AU)' if len(sol.t_events[1]) else
                      'fell into Sun' if len(sol.t_events[2]) else 'integrator failure: ' + sol.message)
            break
        t, y = t1, sol.y[:, -1]
        if time.time() - t_start > wall_limit:
            reason = 'stopped: step size collapsed (wall-clock limit)'; break
    return np.concatenate(ts), np.concatenate(ys, axis=1), reason


if __name__ == '__main__':
    import sys, time
    out = {}
    t0 = time.time()
    t, y, why = run(None); out['t_newton'] = t; out['y_newton'] = y
    print('Newton', why, f'{time.time()-t0:.0f}s', flush=True)
    t, y, why = run(None, rtol=1e-11); out['t_newton_lo'] = t; out['y_newton_lo'] = y
    print('Newton (rtol 1e-11, error floor)', why, flush=True)
    for k in K_LIST:
        t, y, why = run(C / k)
        out[f't_k{k}'] = t; out[f'y_k{k}'] = y; out[f'why_k{k}'] = why
        print(f'k={k}', why, f't_end={t[-1]:.2f} d', f'{time.time()-t0:.0f}s', flush=True)
    np.savez_compressed(sys.argv[1] if len(sys.argv) > 1 else 'results.npz', **out)
