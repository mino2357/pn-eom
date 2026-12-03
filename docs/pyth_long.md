# Pythagoras の 3 体問題の長時間積分：Newton・1PN・2PN の比較

$G=1$，質量 3・4・5 を 3-4-5 三角形の頂点 $(1,3)$，$(-2,-1)$，$(1,-1)$ に静止状態で置き，$t=100$ まで積分する．運動方程式は Newton，1PN，2PN（[`fokker_2pn.md`](fokker_2pn.md) のラグランジアンをオーダー縮約したもの．保存的な部分だけで，放射反作用は入れていない），および 2PN に 2 体の 3PN 項だけを加えたもの．光速は $c=3000$ と $c=10000$．

| 結果 | 節 |
|---|---|
| 古典解は $t\le100$ の全時刻で 60 桁の計算と $1.3\times10^{-12}$ 以内で一致する | §3 |
| 2PN の解の数値誤差は $t\le100$ で $3\times10^{-11}$ 以下（許容誤差を変えた 2 つの計算の差） | §3 |
| PN 補正は近接遭遇のたびに増幅され，$c=3000$ では $t\approx34$，$c=10000$ では $t\approx42$ 以降，次数ごとに別の軌道になる | §4 |
| 3PN の 2 体項による変化は，2PN による変化の $10^{-2}$–$10^{-4}$ 倍 | §4 |
| 高精度では GBS 外挿法が最も効率がよい．公開の高次 Runge–Kutta 係数表で厳密なのは Fehlberg 7(8) だけ | §5 |

**3PN についての注意**：3 体に固有の 3PN の項は導出されていない（[`fokker_3pn.md`](fokker_3pn.md) §18）．ここでの「2PN + 2 体の 3PN 項」は完全な 3PN ではない．近似の質は §4.3 で見積もる．

プログラムは [`sims/three_body/pyth.rs`](../sims/three_body/pyth.rs)，計算の一式は [`run_pyth_long.sh`](../sims/three_body/run_pyth_long.sh)，図は [`plot_pyth_long.gp`](../sims/three_body/plot_pyth_long.gp)，[`plot_methods.gp`](../sims/three_body/plot_methods.gp)（gnuplot）．

---

## 1. 右辺

**Newton**：$\boldsymbol a_a=-G\sum_{b\neq a}m_b\,\boldsymbol r_{ab}/r_{ab}^3$．

**1PN，2PN**：ラグランジアン $L=L^{(0)}+c^{-2}L^{(2)}+c^{-4}L^{(4)}$（[`fokker_2pn.md`](fokker_2pn.md) 式 (5.1)–(6.3)，[`fokker_L.py`](../sims/three_body/fokker_L.py)）．$L^{(4)}$ は加速度を含むので，運動方程式は一般化された Euler–Lagrange 式

$$
E[L]=\frac{\partial L}{\partial\boldsymbol y}-\frac d{dt}\frac{\partial L}{\partial\boldsymbol v}+\frac{d^2}{dt^2}\frac{\partial L}{\partial\boldsymbol a}=0
$$

である．加速度とその時間微分を低次の運動方程式で置き換えて（オーダー縮約）

$$
\boldsymbol a=\boldsymbol a_0+\frac{\boldsymbol a_1}{c^2}+\frac{\boldsymbol a_2}{c^4},\qquad
m\boldsymbol a_1=E[L^{(2)}](\boldsymbol y,\boldsymbol v,\boldsymbol a_0),\qquad
m\boldsymbol a_2=E[L^{(2)}](\cdot,\boldsymbol a_0+\boldsymbol a_1)-E[L^{(2)}](\cdot,\boldsymbol a_0)+E[L^{(4)}](\boldsymbol y,\boldsymbol v,\boldsymbol a_0,\dot{\boldsymbol a}_0,\ddot{\boldsymbol a}_0) \tag{1.1}
$$

（$\boldsymbol a_0$ は Newton の加速度，$\dot{\boldsymbol a}_0,\ddot{\boldsymbol a}_0$ は Newton の流れに沿った時間微分）．[`pn3.py`](../sims/three_body/pn3.py) と同じ式である．

**実装**（[`pn/mod.rs`](../pn/mod.rs)）：

1. 勾配 $\partial L/\partial\boldsymbol y$，$\partial L/\partial\boldsymbol v$，$\partial L/\partial\boldsymbol a$ は生成コードである．[`gen_rust.py`](../sims/three_body/gen_rust.py) が `fokker_L.py` の式を共通部分式に分けてグラフにし，グラフの上で逆モードの微分を行う．勾配の計算量は変数の数によらず $L$ の数倍で，$L^{(4)}$（3 体）は勾配つきで 14995 演算，$L^{(2)}$ は 721 演算．係数の有理数は厳密なまま出力する（倍精度に丸めない）．
2. 時間微分は記号的には取らない．$\boldsymbol y(t)=\boldsymbol y+\boldsymbol vt+\frac12\boldsymbol a_0t^2$，$\boldsymbol v(t)=\boldsymbol v+\boldsymbol a_0t+\frac12\dot{\boldsymbol a}_0t^2$，$\boldsymbol a(t)=\boldsymbol a_0+\dot{\boldsymbol a}_0t+\frac12\ddot{\boldsymbol a}_0t^2$ を 2 次までの Taylor 級数として勾配のコードに入れると，出力の $t^1$ の係数が $\frac d{dt}$，$t^2$ の係数の 2 倍が $\frac{d^2}{dt^2}$ である（[`num_core/jet.rs`](../num_core/jet.rs)）．$\dot{\boldsymbol a}_0,\ddot{\boldsymbol a}_0$ も Newton の加速度を Taylor 級数の上で評価して得る．
3. 生成コードは数値型について generic で，倍精度・double-double・多倍長と，それぞれの上の Taylor 級数で同じ式が動く．

**2 体の 3PN 項**：Blanchet の Living Review（[arXiv:1310.1528](https://arxiv.org/abs/1310.1528)v6）式 (339) の 3PN の項（書き写し [`lrr339.py`](../sims/two_body/lrr339.py)．本リポジトリの 2 体 3PN ラグランジアンと照合済み：[`fokker_3pn.md`](fokker_3pn.md) §14，§17）を，`gen_rust.py` が記号で評価して Rust にする（872 演算）．3 体ではこれをすべての対について足す：

$$
\boldsymbol a_a\ \to\ \boldsymbol a_a+\frac1{c^6}\sum_{b\neq a}\boldsymbol a^{\rm 3PN,\,2体}(a,b). \tag{1.2}
$$

$G^1$ の項はこれで完全だが，$G^2$–$G^4$ の項のうち 3 個以上の天体が関わるもの（オーダー縮約で第 3 の天体の Newton 加速度が入る項を含む）が欠けている．対数のゲージ定数は $r'_0=1$ とした．

## 2. 検査

`cargo test --release`（24 件）のうち右辺に関するもの：

| 検査 | 結果 |
|---|---|
| 3 体の $\boldsymbol a_0,\boldsymbol a_1,\boldsymbol a_2$ とエネルギーの $c^0,c^{-2},c^{-4}$ の係数を `pn3.py`（JAX の自動微分．微分の取り方が独立）の値と比較．乱数の 6 点，Pythagoras の配置，距離 $10^{-3}$ の近接対の計 8 点（[`pn/testdata/`](../pn/testdata/)，[`make_reference.py`](../sims/three_body/make_reference.py)） | 相対差 $10^{-10}$ 以下（近接対の点は倍精度の桁落ちで $10^{-7}$ 以下） |
| 2 体の 1PN・2PN・3PN の加速度とエネルギーを `lrr339.py` と比較（4 点） | 相対差 $10^{-12}$ 以下 |
| 3 体のコードで第 3 の質量を $10^{-30}$ にすると，2 体の文献式の 1PN・2PN の加速度に一致（double-double．ラグランジアンの勾配＋Taylor 級数＋オーダー縮約と，文献の式とで，共有するコードは数値型だけ） | 差 $10^{-26}$，$10^{-25}$ 以下 |
| 同じ右辺を倍精度と double-double で評価 | 丸めの範囲で一致 |

## 3. 積分と数値誤差

積分は Gragg–Bulirsch–Stoer 外挿法（[`num_core/gbs.rs`](../num_core/gbs.rs)）．正則化はしていない．数値型は double-double（約 31 桁，[`num_core/dd.rs`](../num_core/dd.rs)），許容誤差は 1 ステップあたり相対・絶対とも $10^{-26}$（Newton），$10^{-24}$（PN）．

**古典解の収束**（$t=100$ での質量 3 の $x$ 座標）：

| 数値型 | 許容誤差 | $x_3(100)$ | 右辺の評価回数 |
|---|---|---|---|
| double-double | $10^{-14}$ | 23.077… | $3.0\times10^5$ |
| double-double | $10^{-18}$ | 23.1777368… | $5.1\times10^5$ |
| double-double | $10^{-22}$ | 23.177734272057… | $7.5\times10^5$ |
| double-double | $10^{-26}$ | 23.177734271288025… | $1.07\times10^6$ |
| 多倍長 40 桁 | $10^{-30}$ | 23.17773427128793621743… | $1.41\times10^6$ |
| 多倍長 60 桁 | $10^{-50}$ | 23.177734271287936216458818978… | $4.38\times10^6$ |

$t=100$ での誤差は許容誤差の約 $10^{13}$ 倍である（軌道の不安定性による増幅）．倍精度（誤差の下限 $10^{-16}$）では $t=100$ の値が 3 桁も合わないことになり，「倍精度・正則化なしでは $t\approx55$ 以降，点ごとに収束しない」という以前の観察と合う．double-double，$10^{-26}$ の解は 60 桁の解と，出力した全時刻（間隔 $1/16$）で位置が $1.3\times10^{-12}$ 以内で一致する（$t=100$ では $2.1\times10^{-13}$）．エネルギーの相対変化は $1.1\times10^{-21}$．

**古典解の経過**：最も厳しい近接遭遇は $t=15.8299$ の質量 4 と 5（距離 $4.2\times10^{-4}$，1 体の速さの最大 115，相対速度は約 208）．$t\approx59.4$ の遭遇のあと質量 3 が飛び出し，質量 4 と 5 が連星になる（$t=100$ で質量 3 までの距離 96）．

**2PN の解の数値誤差**：許容誤差 $10^{-24}$ と $10^{-21}$ の計算の位置の差（3 体の最大）は，$c=3000$ で $t\le30$：$4\times10^{-16}$ 以下（比較を倍精度で行った下限），全時刻での最大 $2.8\times10^{-12}$；$c=10000$ で最大 $2.6\times10^{-11}$．図の灰色の線．次数の間の差（下の表）より 9 桁以上小さい．

計算時間（1 コア）：Newton 1 秒，1PN 20–30 秒，2PN 12–17 分（右辺の評価 $4.8$–$7.9\times10^5$ 回，1 回 1.3 ms）．

## 4. 結果

![軌道](../sims/three_body/fig/pyth_long_orbits.png)

![次数の間の差](../sims/three_body/fig/pyth_long_diff.png)

### 4.1 次数の間の位置の差

3 体の位置の差の最大（同じ時刻で比較）：

| $c=3000$ | $t=10$ | $t=16$ | $t=20$ | $t=30$ | $t=100$ |
|---|---|---|---|---|---|
| 1PN − Newton | $3.4\times10^{-3}$ | $1.5\times10^{-2}$ | $4.6\times10^{-2}$ | $0.18$ | $154$ |
| 2PN − 1PN | $6.0\times10^{-7}$ | $4.8\times10^{-5}$ | $1.3\times10^{-3}$ | $2.7\times10^{-3}$ | $17$ |
| (2PN + 2 体の 3PN) − 2PN | $2.7\times10^{-10}$ | $5.6\times10^{-7}$ | $1.1\times10^{-5}$ | $2.3\times10^{-5}$ | $3.3\times10^{-2}$ |

| $c=10000$ | $t=10$ | $t=16$ | $t=20$ | $t=30$ | $t=100$ |
|---|---|---|---|---|---|
| 1PN − Newton | $3.1\times10^{-4}$ | $1.2\times10^{-3}$ | $3.8\times10^{-3}$ | $1.5\times10^{-2}$ | $37$ |
| 2PN − 1PN | $4.8\times10^{-9}$ | $3.1\times10^{-7}$ | $8.1\times10^{-6}$ | $1.8\times10^{-5}$ | $1.4$ |
| (2PN + 2 体の 3PN) − 2PN | $2.0\times10^{-13}$ | $2.9\times10^{-10}$ | $5.5\times10^{-9}$ | $1.1\times10^{-8}$ | $5.9\times10^{-3}$ |

- 差は近接遭遇のたびに段をなして増える．$t=15.83$ の遭遇（$v/c\approx0.07$，$c=3000$）で 2PN − 1PN は約 40 倍，3PN の 2 体項による差は約 1000 倍になる（$t=15$ と $t=16$ の比）．高次の項ほど近接遭遇に集中して効く．
- 次数を 1 つ上げると差は $t\le30$ で $10^{-2}$–$10^{-4}$ 倍になる．この範囲で PN 展開は収束している．
- しかし軌道の不安定性が差を増幅するので，$t=100$ では 1PN と Newton は別の軌道であり，$c=3000$ では 2PN と 1PN も別の軌道である．

### 4.2 軌道の変化

| | 質量 3 が飛び出す前の最後の近接遭遇 | 質量 3 までの距離が 20 を超える時刻 | 残った連星（質量 4，5）の距離の範囲（$t>90$） |
|---|---|---|---|
| Newton | $t\approx59.4$ | 66.4 | 0.006–1.10 |
| $c=10000$，1PN / 2PN | $t\approx42.3$（質量 3 と 5，距離 $2\times10^{-5}$） | 52.4 / 52.4 | 0.22–1.20 / 0.23–1.21 |
| $c=3000$，1PN / 2PN | $t\approx34.0$ | 39.0 / 38.8 | 0.15–0.60 / 0.14–0.56 |

- PN 補正の大きさは $c=3000$ で $10^{-7}$ だが，飛び出す時刻は Newton の約 66 から約 39 に，方向は図のように変わる．どちらの $c$ でも飛び出すのは質量 3 である．
- $c=3000$ では 1PN と 2PN とで飛び出す方向が違う（図の左下）．2PN と「2PN + 2 体の 3PN」は図の上で重なる．$c=10000$ では 1PN と 2PN の方向の違いは小さい．
- $c=10000$ の解は $t=42.3157$ に質量 3 と 5 が距離 $1.9\times10^{-5}$ まで近づく遭遇をもつ（1 体の速さ 564，$v/c\approx0.06$–$0.09$）．古典解にはこの遭遇は無い．$c$ を大きくしても PN の解が古典解に一様に近づくわけではない．

**エネルギー**（図の右下）：各模型のエネルギーは，その模型の解に沿って次の次数の精度でしか保存しない．変化は近接遭遇で生じる．$t=15.83$ の遭遇のあと，$c=3000$ での相対的なずれは 1PN：$3\times10^{-6}$，2PN：$5\times10^{-8}$，2PN + 2 体の 3PN：$2\times10^{-8}$ 程度に留まる（遭遇の瞬間だけはそれぞれ $0.3$，$10^{-3}$，$5\times10^{-5}$ まで振れる．$|E_0|=12.8$ に対して遭遇時の運動エネルギーが数千倍大きいため）．Newton の計算では $10^{-21}$．

### 4.3 「2 体の 3PN 項だけ」という近似の質

同じ近似を 1 つ下の次数で行うと，正しい答（3 体の 2PN）と比べられる．「3 体の 1PN + 2 体の 2PN 項」（`--model 2pn-pair`）と完全な 2PN との位置の差を，2PN の効果そのもの（2PN − 1PN）と比べる：

| $c=3000$ | $t=10$ | $t=16$ | $t=20$ | $t=30$ |
|---|---|---|---|---|
| (1PN + 2 体の 2PN) − 2PN | $1.3\times10^{-9}$ | $6.7\times10^{-7}$ | $1.2\times10^{-5}$ | $3.4\times10^{-5}$ |
| 2PN − 1PN | $6.0\times10^{-7}$ | $4.8\times10^{-5}$ | $1.3\times10^{-3}$ | $2.7\times10^{-3}$ |
| 比 | 0.2% | 1.4% | 0.9% | 1.2% |

（$c=10000$ では比は 0.1%–0.2%．）2 体項は 2PN の効果の 98% 以上を再現する．近接遭遇では第 3 の天体が遠く（$r_{45}/r_{3}\sim10^{-4}$），3 体項が効かないためである．3PN でも同程度と考えると，§4.1 の「3PN の 2 体項による差」は完全な 3PN による差の数 % 以内の近似と見積もられる．これは推定であって，3 体の 3PN の項を導出して確かめたものではない．

なお，2 体の式の対ごとの和だけで作った模型（1PN の 3 体項も落とす．`--model pair2`）は，$t=10$ で完全な 2PN と $1.4\times10^{-5}$ 違う（$c=3000$）．これは 2PN の効果より大きい．1PN では 3 体項を落とせない．

## 5. 積分法の比較

古典解を $t=20$ まで積分し（$t=15.83$ の遭遇を含む），60 桁の解との位置の差を右辺の評価回数に対して測った（[`run_method_compare.sh`](../sims/three_body/run_method_compare.sh)）．

![積分法](../sims/three_body/fig/pyth_methods.png)

| 方法 | 段数 | 倍精度：誤差 $10^{-8}$ 程度に必要な評価回数 | double-double：到達した最小の誤差（評価回数） |
|---|---|---|---|
| GBS 外挿法（次数可変） | – | $2.9\times10^4$（誤差 $1.3\times10^{-7}$） | $3.6\times10^{-21}$（$1.2\times10^5$） |
| Dormand–Prince 5(4) | 7 | $4.6\times10^4$（誤差 $1.2\times10^{-7}$ で頭打ち） | $6.7\times10^{-15}$（$7.1\times10^5$） |
| Fehlberg 7(8) | 13 | $2.0\times10^4$ | $2.0\times10^{-23}$（$1.4\times10^6$） |
| Dormand–Prince 8(7) | 13 | $2.1\times10^4$ | $9.0\times10^{-16}$（$1.7\times10^5$） |
| Verner 9(8) | 16 | $2.0\times10^4$ | $2.5\times10^{-14}$（$1.0\times10^5$） |
| Feagin 10(8) | 17 | $2.6\times10^4$ | $1.2\times10^{-15}$（$8.4\times10^4$） |
| Feagin 12(10) | 25 | $1.9\times10^4$ | $1.1\times10^{-14}$（$6.3\times10^4$） |
| Feagin 14(12) | 35 | $3.2\times10^4$ | $1.8\times10^{-13}$（$6.1\times10^4$） |

- **倍精度**では 7–12 次の埋め込み型 Runge–Kutta 法が GBS より 1.5 倍ほど少ない評価回数で同じ精度に達する．倍精度で得られる精度は $t=20$ で $10^{-8}$–$10^{-9}$ が限界である（丸め誤差が遭遇で増幅される）．Dormand–Prince 5(4) は既存の制御（絶対誤差，刻みの増加率 1.05）のままで，効率が低い．
- **double-double** では，誤差 $10^{-13}$ より先は GBS が最も効率がよい（$10^{-19}$ に $8.6\times10^4$ 回．Fehlberg 7(8) は同程度の精度に $4.5\times10^5$ 回）．次数を自動で上げられるためである．
- **係数表の精度**．[`tools/rk_tableaus.py`](../tools/rk_tableaus.py) は，変換のとき各係数表が次数条件（行和と求積条件）をどこまで満たすかを 50 桁で検査する：

  | 係数表（[DiffEqDevTools.jl](https://github.com/SciML/DiffEqDevTools.jl) `ode_tableaus.jl`） | 条件の残差 |
  |---|---|
  | Fehlberg 7(8) | 0（厳密な有理数） |
  | Dormand–Prince 8(7) | $2\times10^{-18}$ |
  | Feagin 10(8) | $3\times10^{-18}$ |
  | Feagin 12(10) | $5\times10^{-17}$（ほかに $c_2$ が 0.2 でなく 2 になっている誤植．行和で置き換えた） |
  | Verner 9(8) | $2\times10^{-16}$ |
  | Feagin 14(12) | $1\times10^{-16}$ |

  残差が $10^{-17}$ の表では，数値型を高精度にしても 1 ステップの誤差は $10^{-17}$ より小さくならない．実際，Dormand–Prince 8(7) を double-double，許容誤差 $10^{-24}$ で使うと刻みが潰れ，右辺の評価が $2\times10^8$ 回になった．高精度で使える埋め込み型 Runge–Kutta 法は，ここでは Fehlberg 7(8) だけである．より高次の方法を高精度で使うには，厳密な係数（代数的数の閉じた式）をもつ表が必要である．
- 多倍長（`--type mp`，`dashu-float`）は 1 演算が約 1 μs と遅く，Newton の検証（上の 40 桁，60 桁）には使えるが，2PN の右辺（1 回 $10^5$ 演算）には向かない．2PN を 100 桁で積分するには，固定長の多倍長型（quad-double など）が要る．

## 6. 再現の手順

```sh
python3 sims/three_body/gen_rust.py        # 生成コード pn/*_gen.rs（コミット済み．sympy が必要，約 2 分）
python3 sims/three_body/make_reference.py > pn/testdata/pn3_reference.txt   # 検査の参照値（コミット済み．JAX が必要，約 15 分）
cargo test --release
sh sims/three_body/run_pyth_long.sh        # run/ に出力（8 コアで約 20 分）
sh sims/three_body/run_method_compare.sh
gnuplot sims/three_body/plot_pyth_long.gp
gnuplot sims/three_body/plot_methods.gp
```

Python は生成コードと参照値を作るときだけ使う．数値積分は Rust である．

## 7. 次の手順

1. **初期値の摂動に対するカオス**．`pyth --dy i:δ` で初期位置をずらした解を作り，差の成長（どの遭遇で何倍になるか），飛び出す天体・時刻・方向の $\delta$ への依存を調べる．古典解の誤差の増幅が $t=100$ で $10^{13}$ 倍であること（§3）から，$\delta=10^{-13}$ 程度で $t=100$ の軌道が変わると予想される．
2. 3 体に固有の 3PN の項（[`fokker_3pn.md`](fokker_3pn.md) §18）．
3. 固定長の多倍長型と，近接遭遇の正則化．
