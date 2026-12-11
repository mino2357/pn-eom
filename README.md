# pn-eom：ポスト・ニュートン運動方程式の導出と数値計算

一般相対論の $N$ 体問題を，ポスト・ニュートン（PN）展開の運動方程式として **作用から導出し**，**高精度で数値積分する**ためのリポジトリ．

- 導出：調和ゲージの Fokker 作用から $N$ 体 2PN ラグランジアン（[`docs/fokker_2pn.md`](docs/fokker_2pn.md)），2 体 3PN ラグランジアン（[`docs/fokker_3pn.md`](docs/fokker_3pn.md)）．
- 数値計算：Rust．数値型（倍精度・double-double・多倍長）と積分法（外挿法，埋め込み型 Runge–Kutta 法）を差し替えられる．

**成果のまとめ：[`docs/summary.md`](docs/summary.md)**（導出，数値計算の道具，初期値の地図，光速を変えた地図，止めてある計算）

## いま行っていること

**Pythagoras の 3 体問題**（$G=1$，質量 3・4・5 を 3-4-5 三角形の頂点に静止状態で置く）を $t=100$ まで積分し，Newton・1PN・2PN を比べる．結果と検証は [`docs/pyth_long.md`](docs/pyth_long.md)．

| | |
|---|---|
| ![orbits](sims/three_body/fig/pyth_long_orbits.png) | ![differences](sims/three_body/fig/pyth_long_diff.png) |

要点：

- 古典解（Newton）は，double-double の解が多倍長（60 桁）の解と $t\le100$ で $1.3\times10^{-12}$ 以内で一致する．
- PN 補正は $c=3000$ で $10^{-7}$ の大きさだが，近接遭遇のたびに増幅され，$t\approx35$ 以降は Newton と別の軌道になる（質量 3 が飛び出す時刻と方向が変わる）．
- 3PN は **2 体項だけ**を入れた近似である．3 体に固有の 3PN の項はまだ導出されていない（下の「できていないこと」）．

### 初期値の摂動とカオス

- [`docs/pyth_perturb.md`](docs/pyth_perturb.md)：質量 3 の初期位置をずらしたときの軌道，衝突軌道，脱出の分岐図と拡大．
- [`docs/pyth_candidates.md`](docs/pyth_candidates.md)：ほかの候補と，脱出の帯とその縁．
- [`docs/pyth_pn_chaos.md`](docs/pyth_pn_chaos.md)：同じ分岐構造を 1PN・2PN で比べる．分岐点は $1.135\times10^4/c^2$ だけ動く．

### 次の目標

1. **初期値の摂動に対するカオス**：Pythagoras の問題で初期値をわずかにずらしたとき，どの時刻のどの近接遭遇で差が増幅されるか，脱出する天体・時刻・方向がどう変わるかを調べる．`pyth --dy i:δ` で初期位置の成分をずらせるようにしてある（多倍長で $\delta$ を $10^{-60}$ などに取れる）．
2. 3 体に固有の 3PN の項（[`docs/fokker_3pn.md`](docs/fokker_3pn.md) §18）．
3. 近接遭遇の正則化（現在は正則化なし．高精度の数値型と適応刻みで通している）．

## 使い方

```sh
cargo test --release                                   # 単体検査（初回のビルドは 5 分ほど）
cargo run --release --bin pyth -- --model N --type dd --tol 1e-26 --tend 100 --out run/N
cargo run --release --bin pyth -- --model 2pn --c 3000 --type dd --tol 1e-24 --tend 100 --out run/c3000_2pn
sh sims/three_body/run_pyth_long.sh                    # 文書の計算を全部（8 コアで約 20 分）
gnuplot sims/three_body/plot_pyth_long.gp              # 図（sims/three_body/fig/）
```

`pyth` のオプション：

| オプション | 値（既定値） | 内容 |
|---|---|---|
| `--model` | `N`，`1pn`，`2pn`，`3pn-pair`，`2pn-pair`，`pair1`，`pair2`（`N`） | 運動方程式．`3pn-pair` は 2PN + 2 体の 3PN 項 |
| `--c` | 数 | 光速（$G=1$ の単位）．PN の模型で必須 |
| `--type` | `f64`，`dd`，`mp`（`dd`） | 倍精度，double-double（約 31 桁），多倍長（`--digits`，既定 100 桁） |
| `--method` | `gbs`，`dop54`，`rkf78`，`dp87`，`verner98`，`feagin108`，`feagin1210`，`feagin1412`（`gbs`） | 積分法 |
| `--tol` | 数（`1e-22`） | 1 ステップの許容誤差（相対・絶対） |
| `--tend`，`--dt-out` | 数（`100`，`0.0625`） | 終了時刻，出力の時間間隔 |
| `--dy i:δ` | | 初期位置の第 $i$ 成分（0–8）に $\delta$ を加える |
| `--out`，`--ref` | | 出力ファイルの接頭辞，比較する別の計算の `.dat` |

## 構成

| 場所 | 内容 |
|---|---|
| [`num_core/`](num_core/) | 数値計算の部品（下の表） |
| [`pn/`](pn/) | PN の右辺．`lagr_gen.rs`，`pair_gen.rs` は生成コード（[`sims/three_body/gen_rust.py`](sims/three_body/gen_rust.py)） |
| [`sims/three_body/`](sims/three_body/) | 3 体問題：ラグランジアン（`fokker_L.py`），Rust の実行プログラム（`pyth.rs`），gnuplot の図 |
| [`sims/two_body/`](sims/two_body/)，[`sims/sun_earth_moon/`](sims/sun_earth_moon/) | 2 体の 3PN の文献式，太陽・地球・月 |
| [`docs/`](docs/) | 導出の文書と記号計算のスクリプト |
| [`tools/rk_tableaus.py`](tools/rk_tableaus.py) | Runge–Kutta 法の係数表の変換と検査 |

`num_core/`：

| ファイル | 内容 |
|---|---|
| `real.rs` | 数値型のトレイト `Field`（四則・平方根・対数），`Real`（順序・倍精度への変換） |
| `dd.rs`，`mp.rs` | double-double，多倍長（`dashu-float`） |
| `jet.rs` | 切り詰めた Taylor 級数（時間微分を取るための Taylor mode の自動微分） |
| `smp_vector.rs` | 時刻つきのベクトル（数値型について generic） |
| `dop54.rs` | Dormand–Prince 5(4) |
| `erk.rs`，`tableaus/` | 係数表で動く埋め込み型 Runge–Kutta 法：Fehlberg 7(8)，Dormand–Prince 8(7)，Verner 9(8)，Feagin 10(8)・12(10)・14(12) |
| `gbs.rs` | Gragg–Bulirsch–Stoer 外挿法（次数可変） |
| `solver.rs` | 積分法の共通の呼び出し口 |

### 右辺の作り方

2PN の右辺は，ラグランジアン $L=L^{(0)}+c^{-2}L^{(2)}+c^{-4}L^{(4)}$（`fokker_L.py`）から次の手順で作る．

1. `gen_rust.py` が $L^{(2)}$，$L^{(4)}$ の式のグラフを作り，逆モードの微分で位置・速度・加速度についての勾配を求めて Rust のコードにする（$L^{(4)}$ は勾配つきで約 1.5 万演算）．有理数の係数は厳密なまま出力する．
2. 一般化された Euler–Lagrange 式 $\partial L/\partial y-\frac d{dt}\partial L/\partial v+\frac{d^2}{dt^2}\partial L/\partial a$ の時間微分は，Rust 側で勾配を Taylor 級数（`Jet`）の上で評価して取る．
3. 加速度を低次の運動方程式で置き換える（オーダー縮約）．

生成コードは数値型について generic なので，同じ式が倍精度・double-double・多倍長・Taylor 級数で動く．

### 積分法について

- 高精度（double-double 以上）では **GBS 外挿法**が最も少ない計算量で済む．
- 公開されている高次の Runge–Kutta 法の係数表のうち，次数条件を厳密に満たすのは Fehlberg 7(8) だけだった．他は $10^{-16}$–$10^{-18}$ までしか満たさず，倍精度専用である（[`docs/pyth_long.md`](docs/pyth_long.md) §5）．

## できていないこと

- **3 体に固有の 3PN の項**．2 体の 3PN は全部の部分を導出し文献と照合してあるが，3 個の天体が同時に関わる 3PN の項（$G^2$ の 3PN，$G^3$，$G^4$ の 3 体・4 体・5 体項）は導出していない．私の知る限り，すべての項が閉じた形で与えられた文献もない．`3pn-pair` はこれらを落とした近似である．
- 放射反作用（2.5PN，3.5PN）は入れていない．保存的な部分だけである．
- 近接遭遇の正則化．

## 参考文献

- E. Hairer, S. P. Nørsett, G. Wanner, *Solving Ordinary Differential Equations I: Nonstiff Problems*, 2nd ed., Springer (1993)．
- L. Blanchet, *Gravitational Radiation from Post-Newtonian Sources and Inspiralling Compact Binaries*, Living Rev. Relativ. **17**, 2 (2014), [arXiv:1310.1528](https://arxiv.org/abs/1310.1528)．
- L. Bernard, L. Blanchet, A. Bohé, G. Faye, S. Marsat, Phys. Rev. D **93**, 084037 (2016), [arXiv:1512.02876](https://arxiv.org/abs/1512.02876)．
- Y.-Z. Chu, Phys. Rev. D **79**, 044031 (2009), [arXiv:0812.0012](https://arxiv.org/abs/0812.0012)．
- S. F. Portegies Zwart, T. C. N. Boekholt, E. Por, A. S. Hamers, S. L. W. McMillan, [arXiv:2109.11012](https://arxiv.org/abs/2109.11012)．
- V. Szebehely, C. F. Peters, Astron. J. **72**, 876 (1967)（Pythagoras の 3 体問題）．
- 係数表：[DiffEqDevTools.jl](https://github.com/SciML/DiffEqDevTools.jl)（MIT ライセンス）の `ode_tableaus.jl`．
