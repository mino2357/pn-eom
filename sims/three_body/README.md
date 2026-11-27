# 3 体問題：Newton・1PN・2PN（調和ゲージの Fokker ラグランジアン）

- `fokker_L.py`：$N$ 体 2PN ラグランジアン（`docs/fokker_2pn.md` 式 (5.1)–(6.3)）を sympy で構成．
- `eom_ad.py`，`pn3.py`：自動微分（JAX）で Euler–Lagrange 方程式を作り，オーダー縮約した加速度とエネルギーを返す．
- `pythagorean.py T_END out.npz c1 c2 ...`：ピタゴラス 3 体問題（G = 1，質量 3・4・5）を Newton と各 c の 1PN・2PN で積分．速さが c を超えたら停止．
- `plot_pyth.py out.npz fig.png c1 c2 ...`：軌道と次数間の位置の差の図．

必要：`pip install numpy scipy sympy jax matplotlib`．

## 1PN の 3 つの力学系（`docs/pn1_dynamics.md`）

- `pn1_systems.py`：(A) 縮約した運動方程式，(B) ラグランジアンを厳密に解く系，(C) ハミルトニアン，および保存量．
- `pyth_1pn.py T out.npz c1 c2 ...`，`plot_1pn.py`：ピタゴラス問題での比較と図（`fig/pyth_1pn_systems.png`）．
- `check_noether_1pn.py`：E, P, J, G − Pt の保存の確認．

## 2PN の保存量（`docs/pn2_conserved.md`）

- `conserved_2pn.py`：Ostrogradsky 運動量 p, q と，2 体での重心 G の係数の当てはめ．
- `conserved_2pn_b.py`，`fitG3b.py`：G の速度によらない部分の構成と，3 体項 f(x, y; z) の同定．
- `noether_2pn.py`：E, P, J と陽な G（`G_explicit`）．実行すると保存の c 依存を表示．
- `check_G_explicit.py`：dG/dt = P を次数ごとに直接確認．
- `fitE2.py`：2 体の 2PN エネルギーの陽な係数．
- `pyth_noether_2pn.py T out.npz c1 c2 ...`，`plot_noether_2pn.py`：ピタゴラス問題での保存量のずれと図（`fig/pyth_2pn_noether.png`）．
