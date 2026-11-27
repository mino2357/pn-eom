# 3PN の Fokker 作用：記号計算スクリプト（`docs/fokker_3pn.md`）

| スクリプト | 内容 | 文書の節 |
|---|---|---|
| `action_pn3.py out.pkl` | 切り詰めた場を作用密度に代入し $c^{-10}$ まで展開（成分の多項式） | §3 |
| `invariants.py out.pkl inv.pkl` | 回転不変な縮約の線形結合への書き直し（厳密な一致を確認） | §3 |
| `tex_action.py inv.pkl n` | $\mathcal L_n$ の LaTeX 出力 | §3 |
| `matter_pn3.py` | 切り詰めた場の計量と質点ラグランジアン（$c^{-6}$ まで） | §2 |
| `fieldeq_check.py out.pkl` | 変分による $\hat R_i$ の方程式の再現，恒等式 (4.2) | §4 |
| `pm1.py` | $G^1$ の部分：1PM の作用の PN 展開と，2PN の Fokker ラグランジアンとの照合（`sims/three_body/eom_ad.py` を使う） | §7 |
| `g2.py NMAX out.pkl` | $G^2$ の 2 体型の項（3 次元，解析接続） | §8.5–8.6 |
| `g2d.py NMAX out.pkl` | 同（次元正則化）．`NMAX` = 6, 8, 10 が 1PN, 2PN, 3PN | §8.7–8.9 |
| `vertex_formula_check.py` | 2 次形式 (8.4) と 3 点頂点 (8.8) の添字表示を成分の直接展開と照合 | §8.2–8.3 |
| `g2_pole_breakdown.py` | 3PN の極の留数の内訳と，極をもつ基本積分の表 | §8.8 |
| `g2_check.py out.pkl` | 2PN の Fokker ラグランジアンの $G^2$ の部分との照合 | §8.6 |
| `g2_testmass.py out.pkl` | 試験粒子極限（ブーストした調和座標 Schwarzschild の測地線）との照合 | §8.10 |
| `g2_eom_check.py [cache.npz]` | Living Review 式 (339) の $G^1$，$G^2$ の項との照合（既知の加速度を Euler–Lagrange 式に代入） | §8.11 |
| `onebody_static.py NG Kmax` | 静的な $G^nm_a^nm_b$ の項（$K$ を大きく取れる軽い計算） | §9.9 |
| `kite.py` | 2 ループの質量 0 の 2 点積分（整数の指数）の $\Gamma$ 関数への還元 | §10 |
| `kite_check_2pn.py` | 2PN の静的な 2 ループ積分 $\mathcal J(ab|ab)$，$\mathcal J(ab|ba)$ を運動量空間の還元で再現 | §10 |
| `feyn.py` | 運動量空間での木構造の図の計算系（ベクトルの内積で式を持つ．$d$ 次元で厳密） | §11 |
| `feyn_g2.py W [parts]` | その計算系による $G^2$ の再導出と，`g2.py`・`g2d.py` との照合（`W` = 0, 2 が 1PN, 2PN） | §11 |
| `feyn2.py` | 2 ループの部分：源のテンソルの取り出し，4 点頂点，質点の源，$K$ への還元 | §12 |
| `feyn_kite_static.py` | 2 ループの項 $(\mathcal E^{ab},\mathcal E^{ab})$ の静的な値（10）の確認 | §12.2 |
| `feyn_g3.py` | $G^3m_a^2m_b^2$ の静的な項の全部の図（合計 3） | §12.2 |
| `onebody_data.py` | `onebody_eval.py 3 8` の出力（$G^2m_a^2m_b$，$G^3m_a^3m_b$ の係数） | §9.7 |
| `g2_pair_data.py` | `g2d.py 10` の出力（$G^2m_a^2m_b$ の係数，$c^{-2},c^{-4},c^{-6}$） | §8.9 |
| `onebody.py` | 任意に動く 1 個の質点の計量を $G$ のべきで反復（$d=3+\varepsilon$，1 中心の関数の代数） | §9.2–9.3 |
| `onebody_eval.py NG WMAX out.pkl [Kmax] [cache]` | その計量の中の試験粒子のラグランジアン（$G^nm_a^nm_b$ の部分）．余分な次元の成分数 $K$ についての接続を含む | §9.1，§9.5 |
| `onebody_check.py out.pkl` | $G^1$（`pm1.py`），$G^2$（`g2d.py`）との照合 | §9.6 |
| `onebody_testmass.py out.pkl` | 等速運動する物体のまわりの測地線（調和座標 Schwarzschild，$\mathcal M^4$ まで）との照合 | §9.7 |

必要：`pip install sympy numpy jax`．実行時間は合計数分．
