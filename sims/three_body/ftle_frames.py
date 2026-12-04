"""Still images (no movie) of an ftle_adaptive.py run at chosen times, quick enough for progress reports.
  python3 ftle_frames.py OUT X0 X1 NX Y0 Y1 NY DEST TIMES [VMAX (25)] [TITLE]
TIMES: comma separated, e.g. 10,20,30,40.  Writes DEST/img_tXX.png (with axes) and DEST/pix_tXX.png (one pixel per
grid point, no axes)."""
import sys, os, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
OUT = sys.argv[1]
X0, X1, NX, Y0, Y1, NY = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), int(sys.argv[7])
DEST = sys.argv[8]; TIMES = [float(z) for z in sys.argv[9].split(',')]
VMAX = float(sys.argv[10]) if len(sys.argv) > 10 else 25.0
TITLE = sys.argv[11] if len(sys.argv) > 11 else 'Newtonian three-body problem'
meta = open(OUT + '.meta').read().split()
NT, TEND, DT = int(meta[0]), float(meta[1]), float(meta[2]); FMT = meta[3] if len(meta) > 3 else 'f32'
REC = np.dtype([('i', '<u4'), ('j', '<u4'), ('v', '<f4' if FMT == 'f32' else '<u2', (NT,))])
os.makedirs(DEST, exist_ok=True)
r = np.memmap(OUT + '.bin', dtype=REC, mode='r'); n = len(r)
I = np.array(r['i']); J = np.array(r['j'])

def decode(v):
    v = np.asarray(v)
    if FMT == 'f32': return v.astype(np.float32)
    out = v.astype(np.float32) / 1000 - 5; out[v == 65535] = np.nan; return out

def fill(vals):
    A = np.full((NY + 1, NX + 1, vals.shape[1]), np.nan, dtype=np.float32); A[J, I] = vals
    Cg = A[::8, ::8]
    for _ in range(400):
        miss = np.isnan(Cg[:, :, 0])
        known = ~miss
        if known.all() or not known.any(): break
        P = np.pad(Cg, ((1, 1), (1, 1), (0, 0)), constant_values=np.nan)
        nb = np.stack([P[:-2, 1:-1], P[2:, 1:-1], P[1:-1, :-2], P[1:-1, 2:]])
        cnt = (~np.isnan(nb[:, :, :, 0])).sum(0)
        with np.errstate(invalid='ignore'):
            avg = np.nansum(nb, axis=0) / np.maximum(cnt, 1)[:, :, None]
        upd = miss & (cnt > 0)
        # only fill coarse points that were never computed (computed points with NaN = run stopped: keep NaN)
        upd &= ~C[::8, ::8]
        if not upd.any(): break
        Cg[upd] = avg[upd]
    A[::8, ::8] = Cg
    for s in (4, 2, 1):
        jj, ii = np.mgrid[0:NY + 1:s, 0:NX + 1:s]
        m = ~((ii % (2 * s) == 0) & (jj % (2 * s) == 0)) & ~C[jj, ii]; ii, jj = ii[m], jj[m]
        i0 = ii - ii % (2 * s); j0 = jj - jj % (2 * s); i1 = np.minimum(i0 + 2 * s, NX); j1 = np.minimum(j0 + 2 * s, NY)
        fx = ((ii - i0) / (2 * s)).astype(np.float32)[:, None]; fy = ((jj - j0) / (2 * s)).astype(np.float32)[:, None]   # float32: no float64 temporaries
        A[jj, ii] = (1 - fx) * (1 - fy) * A[j0, i0] + fx * (1 - fy) * A[j0, i1] + (1 - fx) * fy * A[j1, i0] + fx * fy * A[j1, i1]
    return A

C = np.zeros((NY + 1, NX + 1), dtype=bool); C[J, I] = True
cmap = LinearSegmentedColormap.from_list('greens', ['#000a05', '#06361b', '#0d6b33', '#25a84e', '#7fdc6a', '#e8ffc8'])
cmap.set_bad('#808080')
ks = [int(round(t / DT)) - 1 for t in TIMES]
A = fill(decode(r['v'][:, ks]))
for q, t in enumerate(TIMES):
    img = A[:, :, q]
    plt.imsave(f'{DEST}/pix_t{int(t):02d}.png', img[::-1], cmap=cmap, vmin=0, vmax=VMAX)
    fig, ax = plt.subplots(figsize=(10, 10 * (Y1 - Y0) / (X1 - X0) * 0.9 + 1))
    im = ax.imshow(img, origin='lower', extent=[X0, X1, Y0, Y1], cmap=cmap, vmin=0, vmax=VMAX, interpolation='nearest')
    fig.colorbar(im, ax=ax, label='ln sigma', fraction=0.04)
    ax.set_xlabel('initial x of mass 3'); ax.set_ylabel('initial y of mass 3')
    ax.set_title(f'{TITLE}: ln(sigma) at t = {t:g}\n({n} of {(NX + 1) * (NY + 1)} points integrated; grey: run stopped)', fontsize=10)
    fig.savefig(f'{DEST}/img_t{int(t):02d}.png', dpi=110, bbox_inches='tight'); plt.close(fig)
print('points', n)
