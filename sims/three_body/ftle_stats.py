"""Statistics of an ftle_adaptive.py run against time (over the whole grid, interpolated points included):
quantiles of ln(sigma) and of the FTLE, area fractions above thresholds, mean growth rate d<ln sigma>/dt, and the
time at which each point first exceeds ln(sigma) = 5 and 10.
  python3 ftle_stats.py OUT X0 X1 NX Y0 Y1 NY DEST
Writes DEST/stats.txt (t, quantiles, fractions), DEST/stats.png, DEST/first_time.png."""
import sys, os, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
OUT = sys.argv[1]
X0, X1, NX, Y0, Y1, NY = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), int(sys.argv[7])
DEST = sys.argv[8]; os.makedirs(DEST, exist_ok=True)
NT, DT = 200, 0.1
if os.path.exists(OUT + '.meta'):
    NT = int(open(OUT + '.meta').read().split()[0])
TEND = NT * DT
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

t = DT * np.arange(1, NT + 1)
Q = [0.1, 0.5, 0.9, 0.99]
qs = np.zeros((NT, len(Q))); mean = np.zeros(NT); frac = {k: np.zeros(NT) for k in (5, 10, 15)}
first = {k: np.full((NY + 1, NX + 1), np.nan, dtype=np.float32) for k in (5, 10)}
for c0 in range(0, NT, 20):
    A = fill(np.array(r['v'][:, c0:c0 + 20]))
    for q in range(A.shape[2]):
        k = c0 + q; a = A[:, :, q]; ok = np.isfinite(a)
        qs[k] = np.quantile(a[ok], Q); mean[k] = a[ok].mean()
        for th in frac: frac[th][k] = (a[ok] > th).mean()
        for th in first:
            new = np.isnan(first[th]) & (a > th); first[th][new] = t[k]
np.savetxt(f'{DEST}/stats.txt', np.column_stack([t, mean, qs, frac[5], frac[10], frac[15]]),
           header='t  mean(ln sigma)  q10 q50 q90 q99 (ln sigma)  frac(ln sigma>5) frac(>10) frac(>15)', fmt='%.5g')
fig, axs = plt.subplots(2, 2, figsize=(15, 10))
ax = axs[0, 0]
for q, lab in zip(qs.T, ['10%', 'median', '90%', '99%']): ax.plot(t, q, label=lab)
ax.plot(t, mean, 'k--', label='mean'); ax.set_xlabel('t'); ax.set_ylabel('ln sigma'); ax.set_title('distribution of ln(sigma) over the image'); ax.legend(); ax.grid(alpha=.3)
ax = axs[0, 1]
for q, lab in zip(qs.T, ['10%', 'median', '90%', '99%']): ax.plot(t, q / t, label=lab)
ax.set_ylim(0, 1.5); ax.set_xlabel('t'); ax.set_ylabel('FTLE = ln sigma / t'); ax.set_title('distribution of the FTLE'); ax.legend(); ax.grid(alpha=.3)
ax = axs[1, 0]
for th in frac: ax.plot(t, 100 * frac[th], label=f'ln sigma > {th}  (sigma > {np.exp(th):.0e})')
ax.set_xlabel('t'); ax.set_ylabel('% of the area'); ax.set_title('area that has been stretched strongly'); ax.legend(); ax.grid(alpha=.3)
ax = axs[1, 1]
ax.plot(t[1:], np.diff(mean) / DT, label='d<ln sigma>/dt'); ax.plot(t[1:], np.diff(qs[:, 1]) / DT, label='d(median)/dt', alpha=.7)
ax.set_xlabel('t'); ax.set_title('growth rate of the stretching (peaks = close encounters)'); ax.legend(); ax.grid(alpha=.3)
fig.suptitle('Newtonian Pythagorean problem, initial position of mass 3 in [0.5, 1.5] x [2.72, 3.28] (1921 x 1081 points)')
fig.savefig(f'{DEST}/stats.png', dpi=100, bbox_inches='tight'); plt.close(fig)
fig, axs = plt.subplots(1, 2, figsize=(19, 5.8))
for ax, th in zip(axs, (5, 10)):
    im = ax.imshow(first[th], origin='lower', extent=[X0, X1, Y0, Y1], aspect='auto', cmap='turbo', vmin=0, vmax=TEND, interpolation='nearest')
    fig.colorbar(im, ax=ax, label='t'); ax.set_title(f'first time with ln(sigma) > {th} (blank: not by t = {TEND:g})')
    ax.set_xlabel('initial x of mass 3'); ax.set_ylabel('initial y of mass 3')
fig.savefig(f'{DEST}/first_time.png', dpi=100, bbox_inches='tight'); plt.close(fig)
for k in [int(round(tt / DT)) - 1 for tt in range(5, int(round(TEND)) + 1, 5)]:
    print(f't = {t[k]:4.1f}: mean ln sigma {mean[k]:.2f}, median {qs[k, 1]:.2f}, 90% {qs[k, 2]:.2f}, 99% {qs[k, 3]:.2f};'
          f' area ln sigma > 5: {100 * frac[5][k]:.1f}%, > 10: {100 * frac[10][k]:.1f}%, > 15: {100 * frac[15][k]:.1f}%')
g = np.diff(mean) / DT
pk = [i for i in range(1, len(g) - 1) if g[i] > g[i - 1] and g[i] >= g[i + 1] and g[i] > 0.3]
print('peaks of d<ln sigma>/dt at t =', [round(float(t[i + 1]), 1) for i in pk])
