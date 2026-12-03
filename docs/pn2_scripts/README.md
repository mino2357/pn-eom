# 2PN 導出の検証スクリプト

`docs/2pn_derivation.md` の各段階を検証する sympy/mpmath スクリプト（`pip install sympy mpmath numpy`）．
このディレクトリで実行する（中間結果は pickle で受け渡す）．

| スクリプト | 内容 | 文書 |
|---|---|---|
| `ll_identity.py` | Landau–Lifshitz 恒等式をランダム計量で厳密検証 | §2.1 |
| `lambda3.py` | ジェット変数による展開の共通定義（単体実行は低速） | §3 |
| `l00ii.py` → `xsrc.py` | Λ^{00}+Λ^{ii} を c^-6 まで計算し，X̂ の方程式を導出・照合 | §3.4(d) |
| `lam_pieces.py`, `l0i.py`, `lij.py` | Λ の構造項ごとの寄与，Λ^{0i}, Λ^{ij} | §3.4 |
| `geodesic.py` | 質点ラグランジアンの 2PN 展開 | §4.2 |
| `dalg.py` | 2 粒子場の微分代数と Hadamard 正則化 | §5 |
| `pf_bipolar.py` | 双極座標による Hadamard 有限部分積分 | §5.2, §7.3 |
| `check_sol.py` | 初等関数表示の Poisson 解と有限部分積分の独立照合 | §5.3 |
| `eih_check.py` | N 体 1PN と論文式 (4) の数値照合 | §6 |
| `xg3.py` | X̂ の G³ 項の有限部分積分 | §7.3 |
| `eom2pn.py` → `xhat.py` → `assemble.py` | 正則化値の計算，運動方程式の組立，文献式との照合 | §7 |
| `vecform.py`, `show_regs.py`, `tex_regs.py` | 正則化値のベクトル形への再構成と LaTeX 出力 | §7.2 |

実行順（§7）：`python3 eom2pn.py; python3 xhat.py; python3 xg3.py; python3 assemble.py`（数分〜十数分）．
