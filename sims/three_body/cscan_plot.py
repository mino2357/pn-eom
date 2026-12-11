"""Plots of the scan in the speed of light (cscan.sh): against c, for several times t,
  (a) the distance from the Newtonian solution (largest over the three bodies),
  (b)-(e) the change of the quantities conserved in Newtonian mechanics, evaluated with the Newtonian formulas:
      energy E = sum m v^2/2 - sum m_a m_b/r_ab, momentum P = sum m v, angular momentum L = sum m x cross v,
      centre of mass R = sum m x / M  (P = 0 initially, so R is constant in Newtonian mechanics).
  python cscan_plot.py RUNDIR OUT.png [times, default 5,10,20,40]
Prints the coefficients of 1/c^2 at large c and the value of c below which the orbit differs from the Newtonian one."""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
run, out = sys.argv[1], sys.argv[2]
times = [float(z) for z in (sys.argv[3] if len(sys.argv) > 3 else '5,10,20,40').split(',')]
m = np.array([3.0, 4.0, 5.0])
def load(path):
    rows = [l.split() for l in open(path)]
    c = np.array([np.inf if r[0] == 'inf' else float(r[0]) for r in rows])
    return c, np.array([[float(z) for z in r[1:]] for r in rows])
def quantities(a):
    """a: rows `t, 9 positions, 9 velocities` -> E, P (2), L, R (2)"""
    x = a[:, 1:10].reshape(-1, 3, 3)[:, :, :2]; v = a[:, 10:19].reshape(-1, 3, 3)[:, :, :2]
    E = 0.5 * (m * (v**2).sum(2)).sum(1)
    for i, j in ((0, 1), (0, 2), (1, 2)):
        E -= m[i] * m[j] / np.linalg.norm(x[:, i] - x[:, j], axis=1)
    P = (m[None, :, None] * v).sum(1)
    L = (m * (x[:, :, 0] * v[:, :, 1] - x[:, :, 1] * v[:, :, 0])).sum(1)
    R = (m[None, :, None] * x).sum(1) / m.sum()
    return x, E, P, L, R
cN, aN = load(run + '/newton.txt'); c, a = load(run + '/scan.txt')
xN, EN, PN, LN, RN = quantities(aN); x, E, P, L, R = quantities(a)
E0 = -(3 * 4 / 5.0 + 3 * 5 / 4.0 + 4 * 5 / 3.0)      # Pythagorean problem at rest: -769/60 = -12.8167
print('Newtonian run: largest |E - E0| = %.1e, |P| = %.1e, |L| = %.1e, |R| = %.1e' % (abs(EN - E0).max(), np.linalg.norm(PN, axis=1).max(), abs(LN).max(), np.linalg.norm(RN, axis=1).max()))
cols = ['#84b9f3', '#338ced', '#1b64be', '#0e3d7e']          # one hue, light to dark = early to late
panels = [('distance from the Newtonian solution', 'dx'), ('change of the Newtonian energy |E − E0|', 'dE'),
          ('Newtonian momentum |P|', 'P'), ('Newtonian angular momentum |L|', 'L'), ('displacement of the centre of mass |R|', 'R')]
fig, axs = plt.subplots(2, 3, figsize=(15, 9), facecolor='white'); axs = axs.ravel()
res = {}
for k, t in enumerate(times):
    s = np.isclose(a[:, 0], t); sN = np.isclose(aN[:, 0], t)
    cc = c[s]; o = np.argsort(cc); cc = cc[o]
    y = {'dx': np.linalg.norm(x[s] - xN[sN], axis=2).max(1)[o], 'dE': abs(E[s] - E0)[o], 'P': np.linalg.norm(P[s], axis=1)[o],
         'L': abs(L[s])[o], 'R': np.linalg.norm(R[s], axis=1)[o]}
    res[t] = (cc, y)
    for ax, (title, key) in zip(axs, panels):
        ax.plot(cc, y[key], color=cols[k % 4], lw=1.6, label='t = %g' % t)
    big = cc > 3e5
    coef = {key: np.median(y[key][big] * cc[big]**2) for key in y}
    below = cc[y['dx'] > 0.1]
    print('t = %4g: coefficients of 1/c^2 at c > 3e5: ' % t + ', '.join('%s %.3g' % (key, coef[key]) for key in y)
          + ';  distance > 0.1 for all c below %.4g (largest c with distance > 0.1: %.4g)' % (cc[np.argmax(y['dx'] <= 0.1)], below.max() if len(below) else np.nan))
for ax, (title, key) in zip(axs, panels):
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_title(title, fontsize=12, loc='left', color='#191919')
    ax.set_xlabel('speed of light c (units with G = 1)', color='#666666'); ax.grid(True, which='major', color='#e6e6e6', lw=0.6); ax.set_axisbelow(True)
    for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    for sp in ('left', 'bottom'): ax.spines[sp].set_color('#b0b0b0')
    ax.tick_params(colors='#666666')
    lo, hi = ax.get_ylim()
    cg = np.array([1e3, 1e6]); y0 = res[times[0]][1][key][-1] * (res[times[0]][0][-1] / cg)**2 * 0.2
    ax.plot(cg, y0, color='#9c9c9c', lw=1, ls='--'); ax.text(cg[0] * 1.3, y0[0] * 0.25, '∝ 1/c²', color='#666666', fontsize=10)
    ax.set_ylim(lo, hi)
axs[0].legend(frameon=False, fontsize=10, loc='lower left', title='time')
axs[5].axis('off')
axs[5].text(0.0, 0.95, 'Pythagorean three-body problem (masses 3, 4, 5, from rest)\n1PN (EIH) equations integrated for each c\n(as a mathematical model, no stop at close encounters)\n\n'
            'E, P, L, R: evaluated with the Newtonian formulas;\nconserved in Newtonian mechanics\n(E0 = −12.817, P = L = 0, R = 0 initially).\n\nline colour: light blue = early, dark blue = late',
            va='top', fontsize=11, color='#191919', transform=axs[5].transAxes, linespacing=1.6)
fig.tight_layout(); fig.savefig(out, dpi=130)
