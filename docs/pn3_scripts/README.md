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
| `feyn_g3.py W sector out.pkl` | $G^3m_a^2m_b^2$ の全部の図．`W` = 0 が静的な項，2 が 3PN．`sector` は残す外部ベクトル（`va,aa`，`vb,ab`，`va,vb`）．$d=3+j\delta$ の 3 点で数値評価 | §12.2–12.3 |
| `g3_22.py vaaa.pkl vbab.pkl vavb.pkl [out.pkl]` | 3 つの部分の組み立てと受入検査（極，実数性，静的な値，重複，入れ替え対称性，Lorentz 不変性）．全部通ったときだけ保存（`accepted/g3_m2m2.json`） | §12.3 |
| `boost_check.py [G1 G2 G3]` | Lorentz 不変性の検査（ブーストによる変分の一般化 Euler–Lagrange 式が 0） | §13 |
| `eom_check.py K [rp0 [seed [m1 m2]]]` | $G^K$ の部分を Living Review 式 (339) と照合（既知の解を Euler–Lagrange 式に代入．応答の項を機械的に生成．$K=3$ で $\beta_a$ を決め，$K=4$ は定数なし．各 20 分程度） | §14，§17 |
| `onshell.py` | 式 (339) の解のジェットを $G$ と $1/c^2$ について摂動的に生成（書き写し `lrr339.py` を記号で評価して係数関数に分解） | §17 |
| `detect.py [transverse]` | 検査の検出力：候補の構造の空間で各検査の核を求め，どの検査にも見えない方向を数える（約 20 分） | §15 |
| `registry.py` | 受入検査を通った結果の保管庫（`accepted/`）．`python3 registry.py` で一覧と，生成コードが変わった項目の表示 | §15 |
| `auto.py Na Nb [kmax [ibp\|kite]]` | 自動生成の計算系：任意次数の頂点・質点の頂点・高次の場・図の和を定義から生成（静的な部分） | §16 |
| `ibp.py` | 任意のループ数の質量 0 の 2 点積分：部分積分恒等式の生成と線形消去（Laporta 法，有理数の厳密演算），入れ子の 1 ループ積分による基本積分の評価 | §16.1 |
| `verify_ibp.py` | `ibp.py` の単体検査（`kite.py` との比較，変数変換での不変性，3 ループを 2 つの族で比較） | §16.1 |
| `verify_auto.py` | `auto.py` の単体検査（厳密な作用密度・$-\sqrt{-g_{00}}$ の数値展開との照合） | §16 |
| `auto_check.py` | `auto.py` の受入検査：$G^1$–$G^4$ の静的な値を保管庫の結果と照合，入れ替え対称性，極；登録（約 5 分） | §16.2 |
| `verify_units.py` | 単体検査：各部品を，コードを共有しない総当たりの計算と照合（A–H） | §15 |
| `onebody_data.py` | `onebody_eval.py 3 8` の出力（$G^2m_a^2m_b$，$G^3m_a^3m_b$ の係数） | §9.7 |
| `g2_pair_data.py` | `g2d.py 10` の出力（$G^2m_a^2m_b$ の係数，$c^{-2},c^{-4},c^{-6}$） | §8.9 |
| `onebody.py` | 任意に動く 1 個の質点の計量を $G$ のべきで反復（$d=3+\varepsilon$，1 中心の関数の代数） | §9.2–9.3 |
| `onebody_eval.py NG WMAX out.pkl [Kmax] [cache]` | その計量の中の試験粒子のラグランジアン（$G^nm_a^nm_b$ の部分）．余分な次元の成分数 $K$ についての接続を含む | §9.1，§9.5 |
| `onebody_check.py out.pkl` | $G^1$（`pm1.py`），$G^2$（`g2d.py`）との照合 | §9.6 |
| `onebody_testmass.py out.pkl` | 等速運動する物体のまわりの測地線（調和座標 Schwarzschild，$\mathcal M^4$ まで）との照合 | §9.7 |

必要：`pip install sympy numpy jax mpmath`．実行時間は合計十数分（`feyn_g3.py 2` の 3 つの部分は並列に実行して約 6 分，`verify_units.py` は数分）．
