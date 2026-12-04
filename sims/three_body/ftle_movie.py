"""Movie of an ftle_adaptive.py run with many frames (e.g. 4000 frames at 4K), streamed to ffmpeg without writing
the frames to disk; also key frames with axes.  Works on partial runs (missing points are filled from coarser levels,
missing coarse points from their computed neighbours).
  python3 ftle_movie.py OUT X0 X1 NX Y0 Y1 NY DEST [STEP (1)] [SCALE (1)] [VMAX (25)] [TITLE]
STEP: use every STEP-th frame;  SCALE: shrink the picture by this integer factor;  VMAX: top of the colour scale.
Writes DEST/movie.mp4 (H.264, one time unit per second of video when possible), DEST/key_tXX.png, DEST/computed.png."""
import sys, os, subprocess, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
OUT = sys.argv[1]
X0, X1, NX, Y0, Y1, NY = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), int(sys.argv[7])
DEST = sys.argv[8]; STEP = int(sys.argv[9]) if len(sys.argv) > 9 else 1; SCALE = int(sys.argv[10]) if len(sys.argv) > 10 else 1
VMAX = float(sys.argv[11]) if len(sys.argv) > 11 else 25.0
TITLE = sys.argv[12] if len(sys.argv) > 12 else 'Newtonian three-body problem'
meta = open(OUT + '.meta').read().split()
NT, TEND, DT = int(meta[0]), float(meta[1]), float(meta[2]); FMT = meta[3] if len(meta) > 3 else 'f32'
REC = np.dtype([('i', '<u4'), ('j', '<u4'), ('v', '<f4' if FMT == 'f32' else '<u2', (NT,))])
os.makedirs(DEST, exist_ok=True)
r = np.memmap(OUT + '.bin', dtype=REC, mode='r'); n = len(r)
I = np.array(r['i']); J = np.array(r['j'])

def decode(v):
    if FMT == 'f32': return np.asarray(v, dtype=np.float32)
    out = np.asarray(v).astype(np.float32) / 1000 - 5; out[np.asarray(v) == 65535] = np.nan; return out

def fill(vals):
    A = np.full((NY + 1, NX + 1, vals.shape[1]), np.nan, dtype=np.float32); A[J, I] = vals
    Cg = A[::8, ::8]
    for _ in range(400):
        miss = np.isnan(Cg[:, :, 0])
        if not miss.any() or miss.all(): break
        P = np.pad(Cg, ((1, 1), (1, 1), (0, 0)), constant_values=np.nan)
        nb = np.stack([P[:-2, 1:-1], P[2:, 1:-1], P[1:-1, :-2], P[1:-1, 2:]])
        cnt = (~np.isnan(nb[:, :, :, 0])).sum(0)
        with np.errstate(invalid='ignore'):
            avg = np.nansum(nb, axis=0) / np.maximum(cnt, 1)[:, :, None]
        upd = miss & (cnt > 0); Cg[upd] = avg[upd]
    A[::8, ::8] = Cg
    for s in (4, 2, 1):
        jj, ii = np.mgrid[0:NY + 1:s, 0:NX + 1:s]
        m = ~((ii % (2 * s) == 0) & (jj % (2 * s) == 0)); ii, jj = ii[m], jj[m]
        miss = np.isnan(A[jj, ii]).any(axis=1); ii, jj = ii[miss], jj[miss]
        i0 = ii - ii % (2 * s); j0 = jj - jj % (2 * s); i1 = np.minimum(i0 + 2 * s, NX); j1 = np.minimum(j0 + 2 * s, NY)
        fx = ((ii - i0) / (2 * s)).astype(np.float32)[:, None]; fy = ((jj - j0) / (2 * s)).astype(np.float32)[:, None]   # float32: no float64 temporaries
        A[jj, ii] = (1 - fx) * (1 - fy) * A[j0, i0] + fx * (1 - fy) * A[j0, i1] + (1 - fx) * fy * A[j1, i0] + fx * fy * A[j1, i1]
    return A

cmap = LinearSegmentedColormap.from_list('greens', ['#000a05', '#06361b', '#0d6b33', '#25a84e', '#7fdc6a', '#e8ffc8'])
LUT = (cmap(np.linspace(0, 1, 256))[:, :3] * 255).astype(np.uint8)
frames = list(range(STEP - 1, NT, STEP))
if NT - 1 not in frames: frames.append(NT - 1)
H, W = NY // SCALE, NX // SCALE
H -= H % 2; W -= W % 2
fps = int(min(100, max(10, round(1 / (DT * STEP)))))
ff = subprocess.Popen(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', f'{W}x{H}', '-r', str(fps), '-i', '-',
                       '-c:v', 'libx264', '-preset', 'medium', '-crf', '20', '-pix_fmt', 'yuv420p', f'{DEST}/movie.mp4'], stdin=subprocess.PIPE)
keys = {int(round(k / DT)) - 1: k for k in (5, 10, 20, 30, 40) if k <= TEND}
CH = 8          # frames per block: the peak memory grows with it
# Read the chosen frames of all points in one pass over the file (block by block), as u16/f32 in memory, when that fits
# in about 3 GB; otherwise every block of frames is read from the file again (one pass per block).
fr_all = np.array(frames)
V = None
if n * len(frames) * np.dtype(REC['v'].base).itemsize < 3e9:
    V = np.empty((n, len(frames)), dtype=REC['v'].base)
    for b0 in range(0, n, 50000):
        V[b0:b0 + 50000] = np.asarray(r['v'][b0:b0 + 50000][:, fr_all])
for c0 in range(0, len(frames), CH):
    fr = frames[c0:c0 + CH]
    A = fill(decode(V[:, c0:c0 + len(fr)] if V is not None else r['v'][:, fr]))
    for q, k in enumerate(fr):
        img = A[:-1, :-1, q][::-1][:H * SCALE:SCALE, :W * SCALE:SCALE]
        idx = np.clip(np.nan_to_num(img, nan=0) / VMAX * 255, 0, 255).astype(np.uint8)
        rgb = LUT[idx]; rgb[np.isnan(img)] = 128
        ff.stdin.write(rgb.tobytes())
        if k in keys:
            fig, ax = plt.subplots(figsize=(10, 10 * (Y1 - Y0) / (X1 - X0) * 0.9 + 1))
            im = ax.imshow(A[:, :, q], origin='lower', extent=[X0, X1, Y0, Y1], cmap=cmap, vmin=0, vmax=VMAX, interpolation='nearest')
            fig.colorbar(im, ax=ax, label='ln sigma', fraction=0.04)
            ax.set_xlabel('initial x of mass 3'); ax.set_ylabel('initial y of mass 3')
            ax.set_title(f'{TITLE}: ln(sigma) at t = {keys[k]:g}\n({n} of {(NX + 1) * (NY + 1)} points integrated)', fontsize=10)
            fig.savefig(f'{DEST}/key_t{int(keys[k]):02d}.png', dpi=110, bbox_inches='tight'); plt.close(fig)
ff.stdin.close(); ff.wait()
computed = np.zeros((NY + 1, NX + 1), dtype=bool); computed[J, I] = True
plt.imsave(f'{DEST}/computed.png', computed[::-1][::4, ::4], cmap='gray')
print('points', n, 'frames', len(frames), 'fps', fps, 'size', W, H)
