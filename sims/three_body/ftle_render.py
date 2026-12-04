"""Frames and movie of an ftle_adaptive.py run (also from a partial run: missing points are filled from the coarser
levels by bilinear interpolation, as the adaptive scheme does).
  python3 ftle_render.py OUT X0 X1 NX Y0 Y1 NY DEST [STEP (1)] [SCALE (1)]
Writes DEST/frame_XXXX.png (pixel images, ln sigma), DEST/ftle_t20.png and DEST/lnsigma_t20.png (with axes), and
DEST/movie.mp4 (ffmpeg, if installed) and DEST/movie.webp (960 x 540).  STEP: use every STEP-th time;  SCALE: shrink the
pixel frames by this integer factor (for quick previews)."""
import sys, os, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
OUT = sys.argv[1]
X0, X1, NX, Y0, Y1, NY = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), int(sys.argv[7])
DEST = sys.argv[8]; STEP = int(sys.argv[9]) if len(sys.argv) > 9 else 1; SCALE = int(sys.argv[10]) if len(sys.argv) > 10 else 1
NT, DT = 200, 0.1
if os.path.exists(OUT + '.meta'):
    NT = int(open(OUT + '.meta').read().split()[0])
TEND = NT * DT
REC = np.dtype([('i', '<u4'), ('j', '<u4'), ('v', '<f4', (NT,))])
os.makedirs(DEST, exist_ok=True)
r = np.memmap(OUT + '.bin', dtype=REC, mode='r')
n = len(r); I = np.array(r['i']); J = np.array(r['j'])
frames = list(range(STEP - 1, NT, STEP))
if NT - 1 not in frames: frames.append(NT - 1)

def fill(vals):
    """grid (NY+1, NX+1, k) from the computed points, smooth cells filled level by level"""
    k = vals.shape[1]
    A = np.full((NY + 1, NX + 1, k), np.nan, dtype=np.float32)
    A[J, I] = vals
    # coarse (stride 8) points not computed yet: fill from computed neighbours by repeated averaging, so that a
    # partial first level still gives a complete picture
    Cg = A[::8, ::8]
    for _ in range(400):
        miss = np.isnan(Cg[:, :, 0])
        if not miss.any() or miss.all(): break
        P = np.pad(Cg, ((1, 1), (1, 1), (0, 0)), constant_values=np.nan)
        nb = np.stack([P[:-2, 1:-1], P[2:, 1:-1], P[1:-1, :-2], P[1:-1, 2:]])
        cnt = (~np.isnan(nb[:, :, :, 0])).sum(0)
        avg = np.nansum(nb, axis=0) / np.maximum(cnt, 1)[:, :, None]
        upd = miss & (cnt > 0)
        Cg[upd] = avg[upd]
    A[::8, ::8] = Cg
    for s in (4, 2, 1):
        jj, ii = np.mgrid[0:NY + 1:s, 0:NX + 1:s]
        m = ~((ii % (2 * s) == 0) & (jj % (2 * s) == 0))
        ii, jj = ii[m], jj[m]
        miss = np.isnan(A[jj, ii]).any(axis=1)
        ii, jj = ii[miss], jj[miss]
        i0 = ii - ii % (2 * s); j0 = jj - jj % (2 * s); i1 = np.minimum(i0 + 2 * s, NX); j1 = np.minimum(j0 + 2 * s, NY)
        fx = ((ii - i0) / (2 * s)).astype(np.float32)[:, None]; fy = ((jj - j0) / (2 * s)).astype(np.float32)[:, None]   # float32: no float64 temporaries
        A[jj, ii] = (1 - fx) * (1 - fy) * A[j0, i0] + fx * (1 - fy) * A[j0, i1] + (1 - fx) * fy * A[j1, i0] + fx * fy * A[j1, i1]
    return A

computed = np.zeros((NY + 1, NX + 1), dtype=bool); computed[J, I] = True
from matplotlib.colors import LinearSegmentedColormap
# green colour scale: black -> dark green -> green -> pale yellow-green
cmap = LinearSegmentedColormap.from_list('greens', ['#000a05', '#06361b', '#0d6b33', '#25a84e', '#7fdc6a', '#e8ffc8'])
lmax = 25.0
paths = []
for c0 in range(0, len(frames), 20):
    fr = frames[c0:c0 + 20]
    A = fill(np.array(r['v'][:, fr]))
    for q, k in enumerate(fr):
        img = A[:-1, :-1, q][::-1]                                # 1920 x 1080 pixels, y up
        if SCALE > 1: img = img[::SCALE, ::SCALE]
        rgb = cmap(np.clip(np.nan_to_num(img, nan=0) / lmax, 0, 1))[:, :, :3]
        rgb[np.isnan(img)] = 0.5
        p = f'{DEST}/frame_{k + 1:04d}.png'; plt.imsave(p, rgb); paths.append(p)
    if NT - 1 in fr:
        last = A[:, :, fr.index(NT - 1)]
ext = [X0, X1, Y0, Y1]
TE = int(round(TEND))
for name, data, lab, vmax in ((f'lnsigma_t{TE}', last, f'ln(sigma) at t = {TE}', lmax), (f'ftle_t{TE}', last / TEND, f'FTLE at t = {TE} = ln(sigma)/{TE}', lmax / 20)):
    fig, ax = plt.subplots(figsize=(19.2, 11.6))
    im = ax.imshow(data, origin='lower', extent=ext, aspect='auto', cmap=cmap, vmin=0, vmax=vmax, interpolation='nearest')
    fig.colorbar(im, ax=ax, label=lab, fraction=0.03)
    ax.set_xlabel('initial x of mass 3'); ax.set_ylabel('initial y of mass 3')
    ax.set_title(f'Newtonian Pythagorean problem: {lab} ({n} of {(NX + 1) * (NY + 1)} points integrated, the rest interpolated)')
    fig.savefig(f'{DEST}/{name}.png', dpi=100, bbox_inches='tight'); plt.close(fig)
# computed-point map (adaptivity)
plt.imsave(f'{DEST}/computed.png', computed[::-1], cmap='gray')
# movie: MP4 (H.264, 1920 x 1080 / SCALE) with the ffmpeg command, and an animated WebP (960 x 540) for web pages
import shutil, subprocess
if shutil.which('ffmpeg'):
    subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-framerate', str(20 // STEP if STEP < 20 else 1), '-pattern_type', 'glob',
                    '-i', f'{DEST}/frame_*.png', '-c:v', 'libx264', '-pix_fmt', 'yuv420p', '-crf', '18', f'{DEST}/movie.mp4'], check=True)
    print('movie.mp4')
from PIL import Image
ims = [Image.open(p).convert('RGB').resize((960, 540), Image.LANCZOS) for p in paths]
ims[0].save(f'{DEST}/movie.webp', save_all=True, append_images=ims[1:], duration=50 * STEP, loop=0, quality=80, method=4)
print('movie.webp')
print('points', n, 'frames', len(paths))
