# 3 体問題：Newton・1PN・2PN（調和ゲージの Fokker ラグランジアン）

- `fokker_L.py`：$N$ 体 2PN ラグランジアン（`docs/fokker_2pn.md` 式 (5.1)–(6.3)）を sympy で構成．
- `eom_ad.py`，`pn3.py`：自動微分（JAX）で Euler–Lagrange 方程式を作り，オーダー縮約した加速度とエネルギーを返す．
- `pythagorean.py T_END out.npz c1 c2 ...`：ピタゴラス 3 体問題（G = 1，質量 3・4・5）を Newton と各 c の 1PN・2PN で積分．速さが c を超えたら停止．
- `plot_pyth.py out.npz fig.png c1 c2 ...`：軌道と次数間の位置の差の図．

必要：`pip install numpy scipy sympy jax matplotlib`．
