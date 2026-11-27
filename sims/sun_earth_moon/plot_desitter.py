"""fig6: lunar node / perigee difference (1PN - Newton) / k^2 over 100 yr, without and with mean-motion matching."""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import analyze as A        # sets fonts / style
from simulate import GM, C

KS = [1, 10, 100, 1000]
d = np.load(sys.argv[1])
outdir = sys.argv[2]
MAS = A.ARCSEC * 1e3

# theory (k = 1): de Sitter = (3/2) GM_sun n_E / (c^2 a_E);  Earth's Schwarzschild perigee term
aE, nE = 1.00000261, np.sqrt(GM.sum() / 1.00000261**3)
th_dS = 1.5 * GM[0] * nE / (C**2 * aE) * 365.25 * MAS
aM, eM = 384399e3 / A.AU, 0.0549; nM = np.sqrt((GM[1] + GM[2]) / aM**3)
th_sch = 3 * (GM[1] + GM[2]) * nM / (C**2 * aM * (1 - eM**2)) * 365.25 * MAS

fig, axs = plt.subplots(2, 2, figsize=(13, 8.5), constrained_layout=True, sharex=True)
rows = [('N0', '平均運動を揃えない（同じ初期座標）'), ('Nm', 'Newton 側の初期速度を調整して平均運動を揃えた')]
table = []
for r, (ref, rlab) in enumerate(rows):
    for c_, (q, qlab, th) in enumerate([('Om', '月の昇交点黄経', th_dS), ('varpi', '月の近地点黄経', th_dS + th_sch)]):
        ax = axs[r, c_]
        ylo, yhi = 0.0, 0.0
        for k in KS:
            refkey = ref if ref == 'N0' else f'Nm{k}'
            t = d[f'pn{k}_t'] / 365.25
            dq = (d[f'pn{k}_{q}'] - d[f'{refkey}_{q}']) * MAS / k**2
            slope = np.polyfit(t, dq, 1)[0]
            table.append((rlab, qlab, k, slope))
            if k <= 100:
                ylo, yhi = min(ylo, dq.min()), max(yhi, dq.max())
            ax.plot(t, dq, color=A.COL[k], lw=0.8, label=f"c' = {A.klabel(k)}（{slope:.2f} mas/年）" + ('：範囲外' if k == 1000 and q == 'varpi' else ''))
        ax.plot(t, th * t, color='#191919', lw=1.4, ls=(0, (1, 1)),
                label=('de Sitter' if q == 'Om' else 'de Sitter + Schwarzschild') + f' {th:.2f} mas/年')
        pad = 0.08 * (yhi - ylo); ax.set_ylim(ylo - pad, yhi + 4 * pad)
        ax.set_title(f'{qlab}：{rlab}', fontsize=11)
        ax.set_ylabel(f'Δ{"Ω" if q == "Om" else "ϖ"}_月 / k²  [ミリ秒角]')
        ax.legend(fontsize=8, loc='upper left')
for ax in axs[1]:
    ax.set_xlabel('時間 [年]')
lo = min(ax.get_ylim()[0] for ax in axs[1]); hi = max(ax.get_ylim()[1] for ax in axs[1])
fig.suptitle('月の軌道の歳差（1PN − Newton）÷ k²，100 年積分：括弧内は直線回帰の傾き', fontsize=12)
fig.savefig(f'{outdir}/fig6_de_sitter.png', dpi=130)
lines = ['| 比較 | 量 | k | 傾き / k² [mas/年] |', '|---|---|---|---|']
lines.append(f'| 理論 | 昇交点 | – | {th_dS:.2f}（de Sitter） |')
lines.append(f'| 理論 | 近地点 | – | {th_dS+th_sch:.2f}（de Sitter + Schwarzschild） |')
for rl, ql, k, s in table:
    lines.append(f'| {rl} | {ql} | {k} | {s:.3f} |')
ab = d['ab']
lines.append('')
lines.append('| k | α（月の地心速度の倍率 − 1） | β（地球–月重心の日心速度の倍率 − 1） |')
lines.append('|---|---|---|')
for k, (a_, b_) in zip(KS, ab):
    lines.append(f'| {k} | {a_:.4e} | {b_:.4e} |')
open(f'{outdir}/summary_desitter.md', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
