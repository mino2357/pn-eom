"""Adaptive FTLE movie data: ln(sigma)(t) at t = 0.1, 0.2, ..., 20 on a (NX+1) x (NY+1) grid of initial positions of
mass 3, computed by `pyth_lc --batch 1` (dual numbers, exact derivatives).

Levels: every 8th point first, then strides 4, 2, 1.  At each finer level a new point is integrated only if the
2s-cell around it is rough: the four corners differ by more than THR in ln(sigma) at one of the sample times, or a
corner is missing / failed.  Otherwise it is filled by bilinear interpolation (by the renderer, ftle_render.py, in the
same way).  Restartable: points already in OUT.bin are not recomputed and the decisions are made again from them.

  python3 ftle_adaptive.py OUT X0 X1 NX Y0 Y1 NY [JOBS (2)] [THR (0.3)] [TEND (20)] [FRAME_DT (0.1)] [C (Newton)]
OUT.bin: records  i (u32), j (u32), ln sigma at t = FRAME_DT, 2 FRAME_DT, ..., TEND: f32 for FRAME_DT = 0.1, otherwise
u16 = (ln sigma + 5) * 1000 (65535 missing);  OUT.meta: 'NT TEND DT FMT C';  OUT.status: progress lines.
C: speed of light for the 1PN (EIH) equations; 0 or absent: Newton.  A 1PN run stops where 2M/(r c^2) > 0.05 for a pair
(1PN no longer valid); every run stops after 120 s of wall-clock time; later frames are missing (grey)."""
import sys, os, subprocess, time, numpy as np
OUT = sys.argv[1]
X0, X1, NX, Y0, Y1, NY = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), int(sys.argv[7])
JOBS = int(sys.argv[8]) if len(sys.argv) > 8 else 2
THR = float(sys.argv[9]) if len(sys.argv) > 9 else 0.3
TEND = float(sys.argv[10]) if len(sys.argv) > 10 else 20.0
DT = float(sys.argv[11]) if len(sys.argv) > 11 else 0.1
CLIGHT = float(sys.argv[12]) if len(sys.argv) > 12 else 0.0
NT = int(round(TEND / DT))
FMT = 'f32' if abs(DT - 0.1) < 1e-12 else 'u16'
SAMPLE = np.arange(int(round(1.0 / DT)) - 1, NT, int(round(1.0 / DT)))   # t = 1, 2, ..., TEND for the decisions
open(OUT + '.meta', 'w').write(f'{NT} {TEND} {DT} {FMT} {CLIGHT}\n')
EXE = './target/release/pyth_lc'
REC = np.dtype([('i', '<u4'), ('j', '<u4'), ('v', '<f4' if FMT == 'f32' else '<u2', (NT,))])
def decode(v):
    if FMT == 'f32': return v.astype(np.float32)
    out = v.astype(np.float32) / 1000 - 5; out[v == 65535] = np.nan; return out
CHUNK = 4000

def status(msg):
    with open(OUT + '.status', 'a') as f:
        f.write(time.strftime('%Y-%m-%d %H:%M:%S ') + msg + '\n')

# sampled values on the grid (NaN = not known), computed mask
G = np.full((NY + 1, NX + 1, len(SAMPLE)), np.nan, dtype=np.float32)
C = np.zeros((NY + 1, NX + 1), dtype=bool)
if os.path.exists(OUT + '.bin'):
    r = np.fromfile(OUT + '.bin', dtype=REC)
    G[r['j'], r['i']] = decode(r['v'][:, SAMPLE]); C[r['j'], r['i']] = True
    status(f'restart with {len(r)} computed points')

def compute(points, s):
    """integrate a list of (i, j) with JOBS processes, CHUNK points per call, append to OUT.bin; the points are taken
    in a hierarchical order (bit-reversed Morton code of the position within the level, a two-dimensional van der
    Corput sequence), so that any prefix of a level covers the picture evenly, with no long-lived holes"""
    pts = list(points)
    if pts:
        def key(p):
            a, b = p[0] // s, p[1] // s; m = 0
            for bit in range(12):
                m |= ((a >> bit) & 1) << (2 * bit) | ((b >> bit) & 1) << (2 * bit + 1)
            return int('{:024b}'.format(m)[::-1], 2)
        pts.sort(key=key)
    for c0 in range(0, len(pts), CHUNK * JOBS):
        block = pts[c0:c0 + CHUNK * JOBS]
        parts = [block[k::JOBS] for k in range(JOBS)]
        procs = []
        for k, part in enumerate(parts):
            if not part: continue
            inp = ''.join('%d %d %.15f %.15f\n' % (i, j, X0 + (X1 - X0) * i / NX, Y0 + (Y1 - Y0) * j / NY) for i, j in part)
            f = open(f'{OUT}.part{k}', 'wb')
            # the input goes through a file: writing it to a pipe would block until the process has read most of it,
            # and the next process would start only then
            with open(f'{OUT}.in{k}', 'w') as fi: fi.write(inp)
            p = subprocess.Popen(['nice', '-n', '5', EXE, '--batch', '1', '--type', 'f64', '--tol', '1e-13', '--tend', str(TEND),
                                  '--frame-dt', str(DT)] + (['--u16', '1'] if FMT == 'u16' else []) + (['--c', str(CLIGHT)] if CLIGHT > 0 else []) + ['--max-wall', '120'], stdin=open(f'{OUT}.in{k}'), stdout=f)
            procs.append((p, f, k))
        for p, f, k in procs:
            p.wait(); f.close()
            r = np.fromfile(f'{OUT}.part{k}', dtype=REC)
            with open(OUT + '.bin', 'ab') as g: g.write(r.tobytes())
            G[r['j'], r['i']] = decode(r['v'][:, SAMPLE]); C[r['j'], r['i']] = True
            os.remove(f'{OUT}.part{k}')
        status(f'computed {int(C.sum())} points in total')

def level_points(s):
    jj, ii = np.mgrid[0:NY + 1:s, 0:NX + 1:s]
    m = ~((ii % (2 * s) == 0) & (jj % (2 * s) == 0)) if s < 8 else np.ones_like(ii, dtype=bool)
    return ii[m], jj[m]

# level 8: everything
ii, jj = level_points(8)
todo = [(i, j) for i, j in zip(ii, jj) if not C[j, i]]
status(f'level 8: {len(ii)} points, {len(todo)} to compute')
compute(todo, 8)
for s in (4, 2, 1):
    ii, jj = level_points(s)
    i0 = ii - ii % (2 * s); j0 = jj - jj % (2 * s)
    i1 = np.minimum(i0 + 2 * s, NX); j1 = np.minimum(j0 + 2 * s, NY)
    corners = np.stack([G[j0, i0], G[j0, i1], G[j1, i0], G[j1, i1]])          # (4, n, ns)
    bad = np.isnan(corners).any(axis=(0, 2))
    spread = np.nanmax(corners, axis=0) - np.nanmin(corners, axis=0)        # (n, ns)
    rough = bad | (np.nan_to_num(spread, nan=1e9).max(axis=1) > THR)
    todo = [(i, j) for i, j, r in zip(ii, jj, rough) if r and not C[j, i]]
    status(f'level {s}: {len(ii)} new points, {int(rough.sum())} rough ({100 * rough.mean():.1f}%), {len(todo)} to compute')
    # fill the smooth ones (bilinear in the 2s-cell) for the decisions of the next level
    fx = ((ii - i0) / (2 * s))[:, None]; fy = ((jj - j0) / (2 * s))[:, None]
    fill = (1 - fx) * (1 - fy) * corners[0] + fx * (1 - fy) * corners[1] + (1 - fx) * fy * corners[2] + fx * fy * corners[3]
    sm = ~rough & ~C[jj, ii]
    G[jj[sm], ii[sm]] = fill[sm]
    compute(todo, s)
status('DONE')
print('DONE')
