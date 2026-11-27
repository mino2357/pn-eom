"""Plots for Sun-Earth-Moon Newton vs 1PN (c' = c/k).  Usage: python3 analyze.py results.npz outdir"""
import sys, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from simulate import GM, C, AU, DAY, K_LIST, YEARS

for f in font_manager.findSystemFonts():
    if 'wqy-zenhei' in f:
        font_manager.fontManager.addfont(f)
plt.rcParams.update({
    'font.family': ['DejaVu Sans', 'WenQuanYi Zen Hei'], 'font.size': 10, 'mathtext.fontset': 'dejavusans',
    'axes.edgecolor': '#9c9c9c', 'axes.labelcolor': '#191919', 'xtick.color': '#666666', 'ytick.color': '#666666',
    'axes.grid': True, 'grid.color': '#e6e6e6', 'grid.linewidth': 0.6, 'axes.spines.top': False,
    'axes.spines.right': False, 'figure.facecolor': '#ffffff', 'axes.facecolor': '#ffffff',
    'text.color': '#191919', 'legend.frameon': False,
})
TXT2 = '#666666'
NEWTON = '#9c9c9c'
COL = {1: '#84b9f3', 10: '#338ced', 100: '#1b64be', 1000: '#0e3d7e', 10000: '#f47230', 100000: '#a8460f'}
LS = {k: ('-' if k <= 1000 else '--') for k in K_LIST}
KM = AU / 1e3
ARCSEC = np.degrees(1) * 3600


def klabel(k):
    return 'c' if k == 1 else ('c/%d' % k if k < 10000 else 'c/10$^{%d}$' % round(np.log10(k)))


def load(path):
    d = np.load(path, allow_pickle=True)
    R = {'N': (d['t_newton'], d['y_newton']), 'N_lo': (d['t_newton_lo'], d['y_newton_lo'])}
    why = {}
    for k in K_LIST:
        R[k] = (d[f't_k{k}'], d[f'y_k{k}']); why[k] = str(d[f'why_k{k}'])
    return R, why


def pos(y, i):
    return y[3 * i:3 * i + 3].T


def vel(y, i):
    return y[9 + 3 * i:9 + 3 * i + 3].T


def helio_emb(y):
    fE, fM = GM[1] / (GM[1] + GM[2]), GM[2] / (GM[1] + GM[2])
    r = fE * pos(y, 1) + fM * pos(y, 2) - pos(y, 0)
    v = fE * vel(y, 1) + fM * vel(y, 2) - vel(y, 0)
    return r, v


def geo_moon(y):
    return pos(y, 2) - pos(y, 1), vel(y, 2) - vel(y, 1)


def elements(r, v, mu):
    h = np.cross(r, v)
    rn = np.linalg.norm(r, axis=1)
    ev = np.cross(v, h) / mu - r / rn[:, None]
    e = np.linalg.norm(ev, axis=1)
    a = 1.0 / (2 / rn - (v**2).sum(1) / mu)
    inc = np.arccos(h[:, 2] / np.linalg.norm(h, axis=1))
    node = np.cross([0, 0, 1.0], h)
    Om = np.arctan2(node[:, 1], node[:, 0])
    # longitude of pericentre  varpi = Om + omega, measured in the ecliptic then along the orbit
    nn = node / np.maximum(np.linalg.norm(node, axis=1), 1e-300)[:, None]
    om = np.arctan2((np.cross(nn, ev) * h).sum(1) / np.linalg.norm(h, axis=1), (nn * ev).sum(1))
    varpi = np.unwrap(Om + om)
    return dict(a=a, e=e, inc=inc, Om=np.unwrap(Om), varpi=varpi)


def common(tA, tB):
    n = min(len(tA), len(tB)); return n


def main(path, outdir):
    os.makedirs(outdir, exist_ok=True)
    R, why = load(path)
    tN, yN = R['N']
    yr = tN / 365.25
    out_lines = []

    # ---------- Fig 1: heliocentric Earth orbit overlays ----------
    fig, axs = plt.subplots(2, 3, figsize=(12, 8), constrained_layout=True)
    rEN = pos(yN, 1) - pos(yN, 0)
    for ax, k in zip(axs.ravel(), K_LIST):
        t, y = R[k]; n = len(t)
        rE = pos(y, 1) - pos(y, 0)
        ax.plot(rEN[:, 0], rEN[:, 1], color=NEWTON, lw=1.0, label='Newton')
        ax.plot(rE[:, 0], rE[:, 1], color=COL[k], lw=1.0, ls=LS[k], label='1PN')
        ax.plot([0], [0], 'o', ms=8, color='#f2a600', mec='white', mew=2)
        ax.set_aspect('equal'); ax.set_xlabel('x [AU]'); ax.set_ylabel('y [AU]')
        dmax = np.max(np.linalg.norm(rE - rEN[:n], axis=1)) * KM
        vc = 30.3e3 / (299792458.0 / k)
        ax.set_title(f"c' = {klabel(k)}    v/c' ≈ {vc:.2g}", fontsize=11)
        ax.text(0.02, 0.02, f'最大位置差 {dmax:.3g} km\n{"" if why[k]=="completed" else "停止: "+why[k]+f" ({t[-1]/365.25:.2f} 年)"}',
                transform=ax.transAxes, color=TXT2, fontsize=9, va='bottom', bbox=dict(fc='white', ec='none', alpha=0.9))
        lim = max(1.35, min(np.abs(rE).max() * 1.05, 60)); ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
        ax.legend(loc='upper right', fontsize=9)
    fig.suptitle('地球の日心軌道（黄道面への射影，10 年）：Newton と 1PN の重ね描き', fontsize=13)
    fig.savefig(f'{outdir}/fig1_earth_orbits.png', dpi=130); plt.close(fig)

    # ---------- Fig 2: geocentric Moon orbit overlays (first year) ----------
    fig, axs = plt.subplots(2, 3, figsize=(12, 8), constrained_layout=True)
    gN, _ = geo_moon(yN)
    m1 = tN <= 365.25
    for ax, k in zip(axs.ravel(), K_LIST):
        t, y = R[k]; g, _ = geo_moon(y); mk = t <= 365.25
        ax.plot(gN[m1, 0] * KM / 1e3, gN[m1, 1] * KM / 1e3, color=NEWTON, lw=0.7, label='Newton')
        ax.plot(g[mk, 0] * KM / 1e3, g[mk, 1] * KM / 1e3, color=COL[k], lw=0.7, ls=LS[k], label='1PN')
        ax.plot([0], [0], 'o', ms=7, color='#257de0', mec='white', mew=2)
        ax.set_aspect('equal'); ax.set_xlabel('x [10³ km]'); ax.set_ylabel('y [10³ km]')
        lim = min(max(520, np.abs(g[mk, :2]).max() * KM / 1e3 * 1.05), 3000)
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
        n = min(len(t), len(tN))
        dd = np.max(np.linalg.norm(g[:n] - gN[:n], axis=1)) * KM
        ax.set_title(f"c' = {klabel(k)}", fontsize=11)
        ax.text(0.02, 0.02, f'10 年間の最大位置差 {dd:.3g} km\n{"" if why[k]=="completed" else "停止: "+why[k]}',
                transform=ax.transAxes, color=TXT2, fontsize=9, bbox=dict(fc='white', ec='none', alpha=0.9))
        ax.legend(loc='upper right', fontsize=9)
    fig.suptitle('月の地心軌道（最初の 1 年，黄道面への射影）：Newton と 1PN の重ね描き', fontsize=13)
    fig.savefig(f'{outdir}/fig2_moon_orbits.png', dpi=130); plt.close(fig)

    # ---------- Fig 3: Earth position difference ----------
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(13, 5), constrained_layout=True, gridspec_kw=dict(width_ratios=[1.6, 1]))
    tl, ylo = R['N_lo']; n = min(len(tl), len(tN))
    floor = np.linalg.norm((pos(ylo, 1) - pos(ylo, 0))[:n] - rEN[:n], axis=1) * KM
    ax.plot(yr[:n][1:], floor[1:], color=NEWTON, lw=1, ls=':', label='数値誤差の目安')
    maxd = {}
    for k in K_LIST:
        t, y = R[k]; n = len(t)
        d = np.linalg.norm(pos(y, 1) - pos(y, 0) - rEN[:n], axis=1) * KM
        maxd[k] = d.max()
        ax.plot(t[1:] / 365.25, d[1:], color=COL[k], ls=LS[k], lw=1.6, label=f"c' = {klabel(k)}")
        ax.text(t[-1] / 365.25 + 0.1, d[-1], klabel(k), color=TXT2, fontsize=9, va='center')
    ax.set_yscale('log'); ax.set_xlabel('時間 [年]'); ax.set_ylabel('|Δr_地球| [km]（1PN − Newton，日心）')
    ax.set_title('地球の位置差の時間変化'); ax.set_xlim(0, YEARS + 1.2); ax.legend(fontsize=9, ncol=2, loc='lower right')
    ks = np.array(K_LIST, float); md = np.array([maxd[k] for k in K_LIST])
    ax2.plot(ks, md, color='#191919', lw=1, zorder=1)
    for k in K_LIST:
        ax2.plot([k], [maxd[k]], 'o', ms=9, color=COL[k], mec='white', mew=2, zorder=2)
    ax2.plot(ks, maxd[1] * ks**2, color=NEWTON, ls='--', lw=1, label='∝ k²（線形応答）')
    ax2.axhline(1.5e8, color=NEWTON, lw=0.8, ls=':'); ax2.text(1.2, 1.9e8, '1 AU', color=TXT2, fontsize=9)
    ax2.set_xscale('log'); ax2.set_yscale('log'); ax2.set_xlabel("縮小倍率 k（c' = c/k）"); ax2.set_ylabel('10 年間の最大 |Δr_地球| [km]')
    ax2.set_title('差の大きさと k の関係'); ax2.legend(fontsize=9, loc='upper left')
    fig.savefig(f'{outdir}/fig3_earth_position_difference.png', dpi=130); plt.close(fig)
    out_lines.append('| k | v/c\' (地球) | 10 年間の最大 |Δr_地球| [km] | 結果 |')
    out_lines.append('|---|---|---|---|')
    for k in K_LIST:
        out_lines.append(f'| {k} | {30.3e3*k/299792458:.3g} | {maxd[k]:.4g} | {why[k]} |')

    # ---------- Fig 4: Moon geocentric differences ----------
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(13, 5), constrained_layout=True)
    gl, _ = geo_moon(ylo); n = min(len(tl), len(tN))
    ax.plot(yr[:n][1:], np.linalg.norm(gl[:n] - gN[:n], axis=1)[1:] * KM, color=NEWTON, ls=':', lw=1, label='数値誤差の目安')
    dN = np.linalg.norm(gN, axis=1)
    for k in K_LIST:
        t, y = R[k]; g, _ = geo_moon(y); n = len(t)
        d = np.linalg.norm(g - gN[:n], axis=1) * KM
        ax.plot(t[1:] / 365.25, d[1:], color=COL[k], ls=LS[k], lw=1.2, label=f"c' = {klabel(k)}")
        dd = np.abs(np.linalg.norm(g, axis=1) - dN[:n]) * KM
        w = int(round(27.32 / (t[1] - t[0]))); nb = len(dd) // w
        if nb >= 1:
            env = dd[:nb * w].reshape(nb, w).max(1); te = t[:nb * w].reshape(nb, w).mean(1) / 365.25
        else:
            env = np.array([dd.max()]); te = np.array([t.mean() / 365.25])
        ax2.plot(te, env, color=COL[k], ls=LS[k], lw=1.6, marker='o' if nb < 15 else None, ms=5, label=f"c' = {klabel(k)}")
    ax.set_yscale('log'); ax.set_xlabel('時間 [年]'); ax.set_ylabel('|Δ(r_月 − r_地球)| [km]')
    ax.set_title('月の地心位置の差（1PN − Newton）'); ax.legend(fontsize=9, ncol=2, loc='lower right')
    ax2.set_yscale('log'); ax2.set_xlabel('時間 [年]'); ax2.set_ylabel('|Δd_地球–月| の月ごとの最大値 [km]')
    ax2.set_title('地球–月距離の差（1PN − Newton，27.3 日ごとの最大値）'); ax2.set_ylim(1e-2, 1e10); ax2.legend(fontsize=9, ncol=2, loc='lower right')
    fig.savefig(f'{outdir}/fig4_moon_difference.png', dpi=130); plt.close(fig)

    # ---------- Fig 5: orbital elements ----------
    rb, vb = helio_emb(yN); EN = elements(rb, vb, GM.sum())
    gN, gvN = geo_moon(yN); MN = elements(gN, gvN, GM[1] + GM[2])
    aE, eE = EN['a'].mean(), EN['e'].mean(); nE = np.sqrt(GM.sum() / aE**3)
    aM, eM = MN['a'].mean(), MN['e'].mean(); nM = np.sqrt((GM[1] + GM[2]) / aM**3)
    th_peri = 3 * GM.sum() * nE / (C**2 * aE * (1 - eE**2)) * 365.25 * ARCSEC          # arcsec/yr at k=1
    th_dS = 1.5 * GM[0] * nE / (C**2 * aE) * 365.25 * ARCSEC * 1e3                     # mas/yr (de Sitter)
    th_sch_M = 3 * (GM[1] + GM[2]) * nM / (C**2 * aM * (1 - eM**2)) * 365.25 * ARCSEC * 1e3
    def peri_passages(t, r):
        rn = np.linalg.norm(r, axis=1); i = np.where((rn[1:-1] < rn[:-2]) & (rn[1:-1] <= rn[2:]))[0] + 1
        y0, y1, y2 = rn[i - 1], rn[i], rn[i + 1]; dx = 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2)
        rp = r[i] + dx[:, None] * (r[i + 1] - r[i - 1]) / 2
        return t[i] + dx * (t[1] - t[0]), np.unwrap(np.arctan2(rp[:, 1], rp[:, 0]))

    def node_passages(t, g):
        i = np.where((g[:-1, 2] < 0) & (g[1:, 2] >= 0))[0]
        f = -g[i, 2] / (g[i + 1, 2] - g[i, 2]); gp = g[i] + f[:, None] * (g[i + 1] - g[i])
        return t[i] + f * (t[1] - t[0]), np.unwrap(np.arctan2(gp[:, 1], gp[:, 0]))

    def passage_diff(fn, sN, s1):
        tN_, lN = fn(*sN); t1_, l1 = fn(*s1); m = min(len(lN), len(l1))
        return tN_[:m] / 365.25, l1[:m] - lN[:m]

    fig, axs = plt.subplots(1, 3, figsize=(15, 4.8), constrained_layout=True)
    fits = {}
    rbN, _ = helio_emb(yN); gN_, _ = geo_moon(yN)
    for k in [kk for kk in K_LIST if why[kk] == 'completed']:
        t, y = R[k]; rb, _ = helio_emb(y); g, _ = geo_moon(y)
        series = [passage_diff(peri_passages, (tN, rbN), (t, rb)),
                  passage_diff(node_passages, (tN, gN_), (t, g)),
                  passage_diff(peri_passages, (tN, gN_), (t, g))]
        scale = [ARCSEC / k**2, ARCSEC * 1e3 / k**2, ARCSEC * 1e3 / k**2]
        fk = []
        for ax, (tt_, dd), sc in zip(axs, series, scale):
            ax.plot(tt_, dd * sc, color=COL[k], lw=1.0, marker='o', ms=3 if len(tt_) > 20 else 6,
                    mec='white', mew=0.8, label=f"c' = {klabel(k)}")
            fk.append(np.polyfit(tt_, dd * sc, 1)[0])
        fits[k] = fk
    tt = yr
    axs[0].plot(tt, th_peri * tt, color='#191919', lw=1.2, ls=(0, (1, 1)), label=f'1PN 理論 {th_peri*1e3:.1f} mas/年')
    axs[1].plot(tt, th_dS * tt, color='#191919', lw=1.2, ls=(0, (1, 1)), label=f'de Sitter {th_dS:.1f} mas/年')
    axs[2].plot(tt, (th_dS + th_sch_M) * tt, color='#191919', lw=1.2, ls=(0, (1, 1)), label=f'de Sitter + Schwarzschild {th_dS+th_sch_M:.1f} mas/年')
    axs[0].set_ylabel('Δϖ_地球 / k²  [秒角]'); axs[0].set_title('地球（地球–月重心）の近日点黄経の差（近日点通過ごと）')
    axs[1].set_ylabel('ΔΩ_月 / k²  [ミリ秒角]'); axs[1].set_title('月の昇交点黄経の差（昇交点通過ごと）')
    axs[2].set_ylabel('Δϖ_月 / k²  [ミリ秒角]'); axs[2].set_title('月の近地点黄経の差（近地点通過ごと）')
    for ax in axs:
        ax.set_xlabel('時間 [年]'); ax.legend(fontsize=8, loc='upper left')
    axs[0].set_ylim(-0.1, 0.6); axs[1].set_ylim(-300, 600); axs[2].set_ylim(-300, 1200)
    fig.suptitle('通過点で測った軌道要素の差（1PN − Newton）÷ k²：線形応答なら k によらず重なる（k ≥ 10⁴ は束縛軌道でないため除外）', fontsize=11)
    fig.savefig(f'{outdir}/fig5_orbital_elements.png', dpi=130); plt.close(fig)

    out_lines.append('')
    out_lines.append('| k | 近日点移動 / k² [mas/年] | 月の昇交点 / k² [mas/年] | 月の近地点 / k² [mas/年] |')
    out_lines.append('|---|---|---|---|')
    out_lines.append(f'| 理論 | {th_peri*1e3:.2f} | {th_dS:.2f}（de Sitter） | {th_dS+th_sch_M:.2f}（de Sitter + Schwarzschild） |')
    for k, (a, b, c_) in fits.items():
        out_lines.append(f'| {k} | {a*1e3:.2f} | {b:.2f} | {c_:.2f} |')
    open(f'{outdir}/summary.md', 'w').write('\n'.join(out_lines) + '\n')
    print('\n'.join(out_lines))


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
