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
    # read through a memory map in blocks (the file can be much larger than the memory)
    r = np.memmap(OUT + '.bin', dtype=REC, mode='r')
    for b0 in range(0, len(r), 100000):
        b = r[b0:b0 + 100000]
        G[b['j'], b['i']] = decode(np.asarray(b['v'][:, SAMPLE])); C[b['j'], b['i']] = True
    status(f'restart with {len(r)} computed points')
    del r, b      # b is a view of the map: keeping it would keep the whole file mapped (and its pages resident)

def morton_key(ii, jj, s):
    """bit-reversed Morton code of the position within the level (vectorized)"""
    a = (ii // s).astype(np.int64); b = (jj // s).astype(np.int64); m = np.zeros_like(a)
    for bit in range(12):
        m |= ((a >> bit) & 1) << (2 * bit) | ((b >> bit) & 1) << (2 * bit + 1)
    rev = np.zeros_like(m)
    for bit in range(24):
        rev |= ((m >> bit) & 1) << (23 - bit)
    return rev

def compute(ii, jj, s):
    """integrate the points (ii, jj) (integer arrays) with JOBS processes, CHUNK points per call, append to OUT.bin;
    the points are taken in a hierarchical order (bit-reversed Morton code of the position within the level, a
    two-dimensional van der Corput sequence), so that any prefix of a level covers the picture evenly"""
    if len(ii) == 0: return
    order = np.argsort(morton_key(ii, jj, s), kind='stable')
    ii = ii[order]; jj = jj[order]
    for c0 in range(0, len(ii), CHUNK * JOBS):
        bi = ii[c0:c0 + CHUNK * JOBS]; bj = jj[c0:c0 + CHUNK * JOBS]
        procs = []
        for k in range(JOBS):
            pi, pj = bi[k::JOBS], bj[k::JOBS]
            if len(pi) == 0: continue
            inp = ''.join('%d %d %.15f %.15f\n' % (i, j, X0 + (X1 - X0) * i / NX, Y0 + (Y1 - Y0) * j / NY) for i, j in zip(pi, pj))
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

def decide(G, C, s, thr, block=200000):
    """level-s decisions in blocks (bounded memory, float32): a new point is rough if its 2s-cell corners are missing
    or differ by more than thr at a sample time; smooth points that were not computed are filled bilinearly in G.
    Returns the rough points not computed yet (ii, jj) and the counts (new points, rough)."""
    ii_all, jj_all = level_points(s)
    todo_i, todo_j = [], []; n_rough = 0
    for b0 in range(0, len(ii_all), block):
        ii = ii_all[b0:b0 + block]; jj = jj_all[b0:b0 + block]
        i0 = ii - ii % (2 * s); j0 = jj - jj % (2 * s)
        i1 = np.minimum(i0 + 2 * s, NX); j1 = np.minimum(j0 + 2 * s, NY)
        c00 = G[j0, i0]; c10 = G[j0, i1]; c01 = G[j1, i0]; c11 = G[j1, i1]          # (n, ns) float32 each
        bad = np.isnan(c00).any(1) | np.isnan(c10).any(1) | np.isnan(c01).any(1) | np.isnan(c11).any(1)
        hi = np.maximum(np.maximum(c00, c10), np.maximum(c01, c11))
        lo = np.minimum(np.minimum(c00, c10), np.minimum(c01, c11))
        hi -= lo; del lo
        rough = bad | (np.nan_to_num(hi, nan=1e9).max(axis=1) > thr); del hi
        n_rough += int(rough.sum())
        todo = rough & ~C[jj, ii]
        todo_i.append(ii[todo]); todo_j.append(jj[todo])
        sm = ~rough & ~C[jj, ii]
        if sm.any():
            fx = ((ii[sm] - i0[sm]) / (2 * s)).astype(np.float32)[:, None]; fy = ((jj[sm] - j0[sm]) / (2 * s)).astype(np.float32)[:, None]
            G[jj[sm], ii[sm]] = (1 - fx) * (1 - fy) * c00[sm] + fx * (1 - fy) * c10[sm] + (1 - fx) * fy * c01[sm] + fx * fy * c11[sm]
        del c00, c10, c01, c11
    return np.concatenate(todo_i), np.concatenate(todo_j), len(ii_all), n_rough

if __name__ == '__main__':
    # level 8: everything
    ii, jj = level_points(8)
    m = ~C[jj, ii]
    status(f'level 8: {len(ii)} points, {int(m.sum())} to compute')
    compute(ii[m], jj[m], 8)
    for s in (4, 2, 1):
        ti, tj, nnew, nrough = decide(G, C, s, THR)
        status(f'level {s}: {nnew} new points, {nrough} rough ({100 * nrough / nnew:.1f}%), {len(ti)} to compute')
        compute(ti, tj, s)
    status('DONE')
    print('DONE')
