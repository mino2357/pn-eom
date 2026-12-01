"""Trace a binary-collision curve in the plane of the initial position (x3, y3) of mass 3 (Newton, pyth_lc).

At each pericentre passage of a pair (a, b), pyth_lc prints the signed relative angular momentum h_z, which is a smooth
function of the initial position (the Levi-Civita regularization makes the flow smooth through the collision).
A collision curve of a given encounter is the zero set H(x3, y3) = 0 of h_z at that passage.  Starting from a point
near the curve, the curve is followed by continuation in x3: predict y3 by linear extrapolation, correct with the
secant method in y3 on H, identify the encounter as the passage of the same pair closest in time to the previous one.

  python3 trace_collision.py OUT x0 y0 a b t_c dx xmin xmax
Rows of OUT: x3 y3 t_c h_z q  (written as they are found, both directions from the start)."""
import subprocess, sys
from decimal import Decimal as D, getcontext
getcontext().prec = 40
OUT, x0, y0, A, B, tc0, DX, XMIN, XMAX = sys.argv[1], D(sys.argv[2]), D(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6]), D(sys.argv[7]), D(sys.argv[8]), D(sys.argv[9])
EXE = './target/release/pyth_lc'

def H(x, y, tc):
    """(t, h_z, q) of the passage of pair (A, B) closest in time to tc, or None"""
    out = subprocess.run([EXE, '--tend', '%.3f' % (tc + 0.5), '--y0', '%s,%s,0,-2,-1,0,1,-1,0' % (x, y), '--peri-rmax', '0.2',
                          '--tol', '1e-24'], capture_output=True, text=True, timeout=600).stdout
    best = None
    for line in out.splitlines():
        w = line.split()
        if len(w) == 6 and w[0] == 'peri:' and int(w[2]) == A and int(w[3]) == B:
            t, h, q = float(w[1]), float(w[4]), float(w[5])
            if abs(t - tc) < 0.3 and (best is None or abs(t - tc) < abs(best[0] - tc)):
                best = (t, h, q)
    return best

def correct(x, y, tc, scale):
    """secant iteration in y for H(x, y) = 0; returns (y, t, h, q, iterations) or None"""
    ya, ra = y, H(x, y, tc)
    if ra is None: return None
    yb = y + D(scale); rb = H(x, yb, tc)
    if rb is None: return None
    for it in range(30):
        if rb[1] == ra[1]: break
        yc = yb - D(rb[1]) * (yb - ya) / (D(rb[1]) - D(ra[1]))
        rc = H(x, yc, tc)
        if rc is None: return None
        ya, ra, yb, rb = yb, rb, yc, rc
        if abs(rb[1]) < 1e-13 or abs(yb - ya) < D('1e-18'):
            return yb, rb[0], rb[1], rb[2], it
    return None

f = open(OUT, 'a')
start = correct(x0, y0, tc0, 1e-9)
if start is None: sys.exit('no collision near the starting point')
y, tc, h, q, _ = start
y_start, tc_start = y, tc
print(x0, y, tc, h, q, file=f, flush=True)
print('start', x0, y, tc, h, q, flush=True)
for sgn in (1, -1):
    xs, ys, ts = [x0], [y_start], [tc_start]
    dx = DX
    while True:
        x = xs[-1] + sgn * dx
        if x < XMIN or x > XMAX: break
        yp = ys[-1] if len(xs) < 2 else ys[-1] + (ys[-1] - ys[-2]) * (x - xs[-1]) / (xs[-1] - xs[-2])
        tp = ts[-1] if len(ts) < 2 else ts[-1] + (ts[-1] - ts[-2]) * float((x - xs[-1]) / (xs[-1] - xs[-2]))
        r = correct(x, yp, tp, 1e-9)
        if r is None or abs(r[1] - tp) > 0.05 or abs(r[0] - yp) > D(50) * dx:
            dx /= 2
            if dx < DX / 1024:
                print('lost the curve at x =', x, flush=True); break
            continue
        y, tc, h, q, it = r
        xs.append(x); ys.append(y); ts.append(tc)
        print(x, y, tc, h, q, file=f, flush=True)
        if it <= 3 and dx < DX: dx = min(DX, dx * 2)
