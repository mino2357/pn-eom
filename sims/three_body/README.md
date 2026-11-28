# 3 体問題：Newton・1PN・2PN（調和ゲージの Fokker ラグランジアン）

- `fokker_L.py`：$N$ 体 2PN ラグランジアン（`docs/fokker_2pn.md` 式 (5.1)–(6.3)）を sympy で構成．
- `eom_ad.py`，`pn3.py`：自動微分（JAX）で Euler–Lagrange 方程式を作り，オーダー縮約した加速度とエネルギーを返す．
- `pythagorean.py T_END out.npz c1 c2 ...`：ピタゴラス 3 体問題（G = 1，質量 3・4・5）を Newton と各 c の 1PN・2PN で積分．速さが c を超えたら停止．
- `plot_pyth.py out.npz fig.png c1 c2 ...`：軌道と次数間の位置の差の図．

必要：`pip install numpy scipy sympy jax matplotlib`．

## 長時間積分（Rust．`docs/pyth_long.md`）

- `pyth.rs`：実行プログラム `pyth`（`cargo run --release --bin pyth -- --model 2pn --c 3000 --out run/c3000_2pn`）．オプションはファイルの先頭とリポジトリの README．
- `gen_rust.py`：`fokker_L.py` と `../two_body/lrr339.py` から Rust の右辺（`pn/lagr_gen.rs`，`pn/pair_gen.rs`）を生成．
- `make_reference.py`：Rust の検査が使う参照値（`pn3.py`，`lrr339.py` の値）を生成．
- `run_pyth_long.sh`，`run_method_compare.sh`：文書の計算の一式，積分法の比較．
- `plot_pyth_long.gp`，`plot_methods.gp`：gnuplot の図（`fig/pyth_long_orbits.png`，`fig/pyth_long_diff.png`，`fig/pyth_methods.png`）．
- `pyth_long.py`：問題の規模を見積もるのに使った Python の試作（積分は Rust に置き換えた）．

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
