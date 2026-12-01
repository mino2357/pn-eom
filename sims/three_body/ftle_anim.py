"""Animation of the finite-time Lyapunov exponent against time (ftle_time.sh output).
  python3 ftle_anim.py run/ftle/wide.log OUT.gif 'title' [DT (0.1)]
Each frame: left FTLE(t) = ln(sigma)/t, right ln(sigma) (total stretching since t = 0), sigma = largest singular value
of d(planar state at t)/d(x3, y3).  Also writes OUT_t05.png, OUT_t10.png, OUT_t20.png (single frames)."""
import sys, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

LOG, OUT, TTL = sys.argv[1], sys.argv[2], sys.argv[3]
DT = float(sys.argv[4]) if len(sys.argv) > 4 else 0.1
rows = [l.split() for l in open(LOG)]
nt = max(len(r) for r in rows) - 4
rows = [r for r in rows if len(r) == nt + 4]
I = np.array([int(r[0]) for r in rows]); J = np.array([int(r[1]) for r in rows])
X = np.array([float(r[2]) for r in rows]); Y = np.array([float(r[3]) for r in rows])
F = np.array([[float(z) for z in r[4:]] for r in rows]); F[F < -1] = np.nan
nx, ny = I.max() + 1, J.max() + 1
G = np.full((nt, ny, nx), np.nan); G[:, J, I] = F.T
t = DT * np.arange(1, nt + 1)
L = G * t[:, None, None]
ext = [X.min(), X.max(), Y.min(), Y.max()]
fmax = np.nanpercentile(G[nt // 4:], 99.5); lmax = np.nanpercentile(L[-1], 99.5)

fig, axs = plt.subplots(1, 2, figsize=(15, 6.6))
ims = [axs[0].imshow(G[0], origin='lower', extent=ext, aspect='auto', interpolation='nearest', cmap='inferno', vmin=0, vmax=fmax),
       axs[1].imshow(L[0], origin='lower', extent=ext, aspect='auto', interpolation='nearest', cmap='viridis', vmin=0, vmax=lmax)]
fig.colorbar(ims[0], ax=axs[0], label='FTLE = ln(sigma) / t'); fig.colorbar(ims[1], ax=axs[1], label='ln(sigma)')
for a in axs: a.set_xlabel('initial x of mass 3'); a.set_ylabel('initial y of mass 3')
sup = fig.suptitle('')
def frame(k):
    ims[0].set_data(G[k]); ims[1].set_data(L[k])
    axs[0].set_title('finite-time Lyapunov exponent'); axs[1].set_title('total stretching ln(sigma)')
    sup.set_text(f'{TTL}\nt = {t[k]:.1f}')
    return ims
for tt in (5, 10, 20):
    k = int(round(tt / DT)) - 1
    if k < nt: frame(k); fig.savefig(OUT.replace('.gif', f'_t{tt:02d}.png'), dpi=100, bbox_inches='tight')
anim = FuncAnimation(fig, frame, frames=nt, blit=False)
anim.save(OUT, writer=PillowWriter(fps=10), dpi=70)
print('frames', nt, 'points', len(rows), 'FTLE colour max', fmax, 'ln sigma colour max', lmax)
