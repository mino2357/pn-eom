"""Pictures of the state at t = 20 on a grid of initial positions of mass 3 (state20.sh output), one file per idea:
  1 position of mass 3 (angle about the centre of mass -> hue, distance -> brightness)
  2 shape of the triangle on the shape sphere (longitude -> hue, latitude -> lightness) and its size
  3 which pair is close: inverse pair distances as R (3-4), G (3-5), B (4-5)
  4 finite-time Lyapunov exponent from the shifted runs: ln(largest singular value of d state(20) / d(x3, y3)) / 20
  5 where an adaptive grid would refine: largest distance on the shape sphere to a neighbouring grid point
  python3 s20_plots.py run/s20/wide.log PREFIX 'title'     (writes PREFIX_1.png ... PREFIX_5.png)"""
import sys, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import hsv_to_rgb

LOG, PRE, TTL = sys.argv[1], sys.argv[2], sys.argv[3]
T, D = 20.0, 1e-5
m = np.array([3.0, 4.0, 5.0]); M = m.sum()
rows = [l.split() for l in open(LOG)]
rows = [r for r in rows if len(r) == 58]
I = np.array([int(r[0]) for r in rows]); J = np.array([int(r[1]) for r in rows])
X = np.array([float(r[2]) for r in rows]); Y = np.array([float(r[3]) for r in rows])
S = np.array([[float(z) for z in r[4:]] for r in rows])          # (n, 54)
nx, ny = I.max() + 1, J.max() + 1
ext = [X.min(), X.max(), Y.min(), Y.max()]

def grid(v, fill=np.nan):
    g = np.full((ny, nx) + v.shape[1:], fill, dtype=float)
    g[J, I] = v
    return g

def planar(s):                     # positions (n, 3, 2), velocities (n, 3, 2)
    p = np.stack([s[:, [3 * b, 3 * b + 1]] for b in range(3)], axis=1)
    v = np.stack([s[:, [9 + 3 * b, 10 + 3 * b]] for b in range(3)], axis=1)
    return p, v

p, v = planar(S[:, :18])
com = (m[None, :, None] * p).sum(1) / M
p = p - com[:, None, :]

def save(fig, k):
    fig.savefig(f'{PRE}_{k}.png', dpi=110, bbox_inches='tight'); plt.close(fig)

def show(img, title, k, cbar=None):
    fig, ax = plt.subplots(figsize=(8.5, 7.5))
    im = ax.imshow(img, origin='lower', extent=ext, aspect='auto', interpolation='nearest', **(cbar or {}))
    ax.set_xlabel('initial x of mass 3'); ax.set_ylabel('initial y of mass 3'); ax.set_title(f'{TTL}\n{title}', fontsize=11)
    if cbar is not None: fig.colorbar(im, ax=ax)
    save(fig, k)

# 1 position of mass 3
r3 = np.hypot(p[:, 0, 0], p[:, 0, 1]); ang = np.arctan2(p[:, 0, 1], p[:, 0, 0])
hsv = np.stack([(ang / (2 * np.pi)) % 1.0, np.full_like(r3, 0.85), 0.25 + 0.75 * np.clip(np.log1p(r3) / np.log1p(20.0), 0, 1)], axis=1)
show(grid(hsv_to_rgb(hsv)), 'position of mass 3 at t = 20: direction from the centre of mass -> hue, distance -> brightness (log, 0-20)', 1)

# 2 shape sphere (mass-weighted Jacobi vectors)
z = p[:, :, 0] + 1j * p[:, :, 1]
mu1 = m[0] * m[1] / (m[0] + m[1]); mu2 = (m[0] + m[1]) * m[2] / M
z1 = np.sqrt(mu1) * (z[:, 1] - z[:, 0]); z2 = np.sqrt(mu2) * (z[:, 2] - (m[0] * z[:, 0] + m[1] * z[:, 1]) / (m[0] + m[1]))
Imom = np.abs(z1) ** 2 + np.abs(z2) ** 2
w = np.stack([np.abs(z1) ** 2 - np.abs(z2) ** 2, 2 * (z1 * np.conj(z2)).real, 2 * (np.conj(z1) * z2).imag], axis=1) / Imom[:, None]
lon = np.arctan2(w[:, 1], w[:, 0]); lat = w[:, 2]
# lightness from latitude: north (counter-clockwise triangle) light, south dark, equator (collinear) full colour
import colorsys
rgb = np.array([colorsys.hls_to_rgb((lo / (2 * np.pi)) % 1.0, 0.5 + 0.4 * la, 0.9) for lo, la in zip(lon, lat)])
fig, axs = plt.subplots(1, 2, figsize=(16, 7.2))
axs[0].imshow(grid(rgb), origin='lower', extent=ext, aspect='auto', interpolation='nearest')
axs[0].set_title('shape of the triangle at t = 20 on the shape sphere:\nlongitude -> hue, latitude -> lightness (light: counter-clockwise, dark: clockwise, vivid: collinear)', fontsize=10)
im = axs[1].imshow(grid(np.log10(np.sqrt(Imom / M))), origin='lower', extent=ext, aspect='auto', interpolation='nearest', cmap='magma')
fig.colorbar(im, ax=axs[1]); axs[1].set_title('size of the triangle at t = 20: log10 sqrt(I / M)', fontsize=10)
for a in axs: a.set_xlabel('initial x of mass 3'); a.set_ylabel('initial y of mass 3')
fig.suptitle(TTL); save(fig, 2)

# 3 pair distances
d = np.stack([np.abs(z[:, 0] - z[:, 1]), np.abs(z[:, 0] - z[:, 2]), np.abs(z[:, 1] - z[:, 2])], axis=1)
inv = 1 / d; inv = inv / inv.max(1, keepdims=True)
show(grid(inv ** 2), 'which pair is close at t = 20: (r_min / r_pair)^2 as R = masses 3-4, G = 3-5, B = 4-5', 3)

# 4 FTLE
s0 = S[:, :18]; sx = S[:, 18:36]; sy = S[:, 36:54]
idx = [0, 1, 3, 4, 6, 7, 9, 10, 12, 13, 15, 16]
Jm = np.stack([(sx - s0)[:, idx], (sy - s0)[:, idx]], axis=2) / D       # (n, 12, 2)
sv = np.linalg.svd(Jm, compute_uv=False)[:, 0]
ftle = np.log(sv) / T
show(grid(ftle), 'finite-time Lyapunov exponent: ln(largest singular value of d(state at t = 20)/d(x3, y3)) / 20', 4,
     dict(cmap='inferno'))

# 5 refinement indicator: largest shape-sphere distance to a neighbour
W = grid(w)
dmax = np.zeros((ny, nx))
for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
    sh = np.roll(np.roll(W, di, axis=1), dj, axis=0)
    dd = np.linalg.norm(W - sh, axis=2)
    if di == 1: dd[:, 0] = 0
    if di == -1: dd[:, -1] = 0
    if dj == 1: dd[0, :] = 0
    if dj == -1: dd[-1, :] = 0
    dmax = np.maximum(dmax, np.nan_to_num(dd))
frac = (dmax > 0.2).mean()
fig, ax = plt.subplots(figsize=(8.5, 7.5))
im = ax.imshow(np.log10(dmax + 1e-6), origin='lower', extent=ext, aspect='auto', interpolation='nearest', cmap='viridis', vmin=-4, vmax=0.3)
fig.colorbar(im, ax=ax, label='log10 (largest distance on the shape sphere to a neighbour)')
ax.contour(np.linspace(ext[0], ext[1], nx), np.linspace(ext[2], ext[3], ny), dmax, levels=[0.2], colors='w', linewidths=0.8)
ax.set_xlabel('initial x of mass 3'); ax.set_ylabel('initial y of mass 3')
ax.set_title(f'{TTL}\nwhere an adaptive grid would refine (white: neighbour distance > 0.2, {100 * frac:.0f}% of the points)', fontsize=11)
save(fig, 5)
print('points', len(rows), 'grid', nx, ny, 'FTLE range', np.nanmin(ftle), np.nanmax(ftle), 'refine fraction', frac)
