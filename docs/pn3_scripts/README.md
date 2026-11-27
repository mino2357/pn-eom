# 3PN の Fokker 作用：記号計算スクリプト（`docs/fokker_3pn.md`）

| スクリプト | 内容 | 文書の節 |
|---|---|---|
| `action_pn3.py out.pkl` | 切り詰めた場を作用密度に代入し $c^{-10}$ まで展開（成分の多項式） | §3 |
| `invariants.py out.pkl inv.pkl` | 回転不変な縮約の線形結合への書き直し（厳密な一致を確認） | §3 |
| `tex_action.py inv.pkl n` | $\mathcal L_n$ の LaTeX 出力 | §3 |
| `matter_pn3.py` | 切り詰めた場の計量と質点ラグランジアン（$c^{-6}$ まで） | §2 |
| `fieldeq_check.py out.pkl` | 変分による $\hat R_i$ の方程式の再現，恒等式 (4.2) | §4 |
| `pm1.py` | $G^1$ の部分：1PM の作用の PN 展開と，2PN の Fokker ラグランジアンとの照合（`sims/three_body/eom_ad.py` を使う） | §7 |

必要：`pip install sympy numpy jax`．実行時間は合計数分．
