"""Overview panels of an ftle_adaptive.py run: ln(sigma) at several times, the first time ln(sigma) exceeds a level
(ignoring short spikes: the value must stay above it for 1 time unit), and the FTLE at the end.
  python3 ftle_overview.py OUT X0 X1 NX Y0 Y1 NY PNG [times, e.g. 5,10,20,30,40]"""
import sys, os, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
OUT = sys.argv[1]
X0, X1, NX, Y0, Y1, NY = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), int(sys.argv[7])
PNG = sys.argv[8]
DT = 0.1; NT = int(open(OUT + '.meta').read().split()[0]); TEND = NT * DT
TIMES = [float(z) for z in sys.argv[9].split(',')] if len(sys.argv) > 9 else [5, 10, 20, 30, TEND]
REC = np.dtype([('i', '<u4'), ('j', '<u4'), ('v', '<f4', (NT,))])
r = np.memmap(OUT + '.bin', dtype=REC, mode='r'); I = np.array(r['i']); J = np.array(r['j'])

def fill(vals):
    A = np.full((NY + 1, NX + 1, vals.shape[1]), np.nan, dtype=np.float32); A[J, I] = vals
    for s in (4, 2, 1):
        jj, ii = np.mgrid[0:NY + 1:s, 0:NX + 1:s]
        m = ~((ii % (2 * s) == 0) & (jj % (2 * s) == 0)); ii, jj = ii[m], jj[m]
        miss = np.isnan(A[jj, ii]).any(axis=1); ii, jj = ii[miss], jj[miss]
        i0 = ii - ii % (2 * s); j0 = jj - jj % (2 * s); i1 = np.minimum(i0 + 2 * s, NX); j1 = np.minimum(j0 + 2 * s, NY)
        fx = ((ii - i0) / (2 * s))[:, None]; fy = ((jj - j0) / (2 * s))[:, None]
        A[jj, ii] = (1 - fx) * (1 - fy) * A[j0, i0] + fx * (1 - fy) * A[j0, i1] + (1 - fx) * fy * A[j1, i0] + fx * fy * A[j1, i1]
    return A

A = fill(np.array(r['v']))                       # (NY+1, NX+1, NT) -- small grids only
t = DT * np.arange(1, NT + 1)
W = int(round(1.0 / DT))
# running minimum over the last time unit (removes the spikes of pericentre passages)
from numpy.lib.stride_tricks import sliding_window_view
Rm = np.full_like(A, np.nan); Rm[:, :, W - 1:] = sliding_window_view(A, W, axis=2).min(axis=3)
def first(th):
    above = Rm > th; f = np.where(above.any(axis=2), t[np.argmax(above, axis=2)], np.nan); return f
ext = [X0, X1, Y0, Y1]
n = len(TIMES) + 2; ncol = 3; nrow = (n + ncol - 1) // ncol
fig, axs = plt.subplots(nrow, ncol, figsize=(7.2 * ncol, 5.6 * nrow)); axs = axs.ravel()
vmax = np.nanpercentile(A[:, :, -1], 99.5)
for ax, tt in zip(axs, TIMES):
    k = int(round(tt / DT)) - 1
    im = ax.imshow(Rm[:, :, k] if k >= W - 1 else A[:, :, k], origin='lower', extent=ext, cmap='inferno', vmin=0, vmax=vmax * max(tt / TEND, 0.25), interpolation='nearest')
    fig.colorbar(im, ax=ax); ax.set_title(f'ln(sigma) at t = {tt:g} (minimum over the last time unit)')
k = len(TIMES)
im = axs[k].imshow(first(10), origin='lower', extent=ext, cmap='turbo', vmin=0, vmax=TEND, interpolation='nearest')
fig.colorbar(im, ax=axs[k]); axs[k].set_title(f'first time with ln(sigma) > 10 for a whole time unit (blank: not by {TEND:g})')
im = axs[k + 1].imshow(A[:, :, -1] / TEND, origin='lower', extent=ext, cmap='inferno', vmin=0, vmax=0.6, interpolation='nearest')
fig.colorbar(im, ax=axs[k + 1]); axs[k + 1].set_title(f'FTLE at t = {TEND:g}')
for ax in axs[:k + 2]:
    ax.set_xlabel('initial x of mass 3'); ax.set_ylabel('initial y of mass 3'); ax.set_aspect('equal')
    ax.plot([1], [3], 'c+', ms=12, mew=2)                              # the Pythagorean problem
    if X0 < 0.5 and X1 > 1.5: ax.add_patch(plt.Rectangle((0.5, 2.71875), 1.0, 0.5625, fill=False, ec='c', lw=1))
for ax in axs[k + 2:]: ax.axis('off')
fig.suptitle(f'Newtonian three-body problem, masses 3 (moved), 4 at (-2, -1), 5 at (1, -1), all at rest: FTLE map ({len(I)} points integrated)\n'
             'cyan +: the Pythagorean problem (1, 3); cyan box: the 1920 x 1080 region', fontsize=13)
fig.savefig(PNG, dpi=90, bbox_inches='tight')
print('saved', PNG)
