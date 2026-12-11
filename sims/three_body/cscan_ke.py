"""Kinetic energy of each body at a fixed time against the speed of light (scan made by cscan.sh).
  python cscan_ke.py OUT.png T RUN[:CMIN:CMAX] [RUN[:CMIN:CMAX] ...]
One row of three panels (masses 3, 4, 5) per RUN; CMIN, CMAX restrict the range of c shown (a zoom).
The dashed line is the Newtonian value (c = inf)."""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out, T = sys.argv[1], float(sys.argv[2])
m = np.array([3.0, 4.0, 5.0])
def load(path):
    rows = [l.split() for l in open(path)]
    c = np.array([np.inf if r[0] == 'inf' else float(r[0]) for r in rows])
    a = np.array([[float(z) for z in r[1:]] for r in rows])
    s = np.isclose(a[:, 0], T)
    v = a[s, 10:19].reshape(-1, 3, 3)
    return c[s], 0.5 * m * (v**2).sum(2)
specs = [z.split(':') for z in sys.argv[3:]]
fig, axs = plt.subplots(len(specs), 3, figsize=(16, 4.3 * len(specs)), facecolor='white', squeeze=False)
for row, sp in enumerate(specs):
    c, ke = load(sp[0] + '/scan.txt'); cN, keN = load(sp[0] + '/newton.txt')
    lo, hi = (float(sp[1]), float(sp[2])) if len(sp) == 3 else (c.min(), c.max())
    k = (c >= lo) & (c <= hi); o = np.argsort(c[k])
    for b in range(3):
        ax = axs[row][b]
        ax.plot(c[k][o], ke[k][o, b], color='#9dc8f7', lw=0.5)
        ax.plot(c[k][o], ke[k][o, b], '.', color='#1b64be', ms=2.2)
        ax.axhline(keN[0, b], color='#666666', lw=1, ls='--')
        ax.text(0.99, 0.97, 'Newton: %.4f' % keN[0, b], transform=ax.transAxes, ha='right', va='top', fontsize=9, color='#666666')
        ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(lo, hi)
        ax.set_title('kinetic energy of mass %d at t = %g  (%d values of c)' % (m[b], T, k.sum()), fontsize=11, loc='left', color='#191919')
        ax.set_xlabel('speed of light c (units with G = 1)', color='#666666')
        ax.grid(True, which='major', color='#e6e6e6', lw=0.6); ax.set_axisbelow(True)
        for s_ in ('top', 'right'): ax.spines[s_].set_visible(False)
        for s_ in ('left', 'bottom'): ax.spines[s_].set_color('#b0b0b0')
        ax.tick_params(colors='#666666', which='both')
fig.tight_layout(); fig.savefig(out, dpi=120)
