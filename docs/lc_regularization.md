# Levi-Civita 正則化，1PN・2PN の組み込み，FTLE の計算

平面 3 体問題の積分プログラム [`sims/three_body/pyth_lc.rs`](../sims/three_body/pyth_lc.rs) で使っている式と，その確かめ方をまとめる．
単位は $G=1$．質量 $m_1,m_2,m_3$，位置 $\boldsymbol x_a$，速度 $\boldsymbol v_a$．平面のベクトルは複素数としても書く．

## 1. 確かめ方

式は次の 2 通りで機械的に確かめられる．

| 検査 | 実行 | 内容 |
|---|---|---|
| 記号計算 | `python3 docs/lc_scripts/lc_check.py` | §2 の方程式の導出，§4 の EIH の式の導出，§5 の時刻の補正（sympy，約 30 秒） |
| 単体テスト | `cargo test --release --bin pyth_lc` | 実装どうしの一致：正則化した方程式と元の方程式（ニュートン・1PN・2PN），EIH と生成コードの 1PN，時刻の補正 |

## 2. Levi-Civita 正則化

近い 2 体 $i,j$ の相対位置 $r=x_i-x_j$（複素数）と時間を

$$r=u^2,\qquad dt=|u|^2\,ds \tag{2.1}$$

と変換する．$M=m_i+m_j$，$P$ を 2 体の相対加速度のうち互いのニュートン引力以外の部分（3 体目による $a_i-a_j$，および PN の補正）とすると，
相対運動 $\ddot r=-Mr/|r|^3+P$ は

$$u''=\frac h2\,u+\frac{|u|^2}{2}\,\bar u\,P,\qquad h'=2\,\mathrm{Re}\!\left(\overline{u\,u'}\,P\right),\qquad t'=|u|^2 \tag{2.2}$$

と同値である（$'=d/ds$）．ここで $h=\tfrac12|v|^2-M/|r|$ は 2 体の Kepler エネルギー，$v=\dot r=2uu'/|u|^2$．
(2.2) は $u=0$（衝突）で正則で，衝突は跳ね返りとして通過する．使う関係：

$$r\cdot v=2\,\mathrm{Re}(\bar u u'),\qquad r\times v=2\,\mathrm{Im}(\bar u u'). \tag{2.3}$$

$r\times v$（相対角運動量）は衝突をまたいで滑らかで，衝突でちょうど 0 を横切る（衝突曲線の追跡に使う）．

状態変数は $(t,u,u',h,\ \boldsymbol X_c,\boldsymbol V_c,\ \boldsymbol x_k,\boldsymbol v_k)$．$\boldsymbol X_c$ は 2 体の重心，$k$ は 3 体目で，

$$\boldsymbol X_c'=|u|^2\boldsymbol V_c,\quad \boldsymbol V_c'=|u|^2\,\frac{m_i\boldsymbol a_i+m_j\boldsymbol a_j}{M},\quad
\boldsymbol x_k'=|u|^2\boldsymbol v_k,\quad \boldsymbol v_k'=|u|^2\boldsymbol a_k, \tag{2.4}$$

$\boldsymbol a_i,\boldsymbol a_j$ は 2 体の互いのニュートン引力を除いた加速度．

切り替え：2 体の距離が `--lc-r`（既定 0.05）未満で，かつ 3 体目までの距離の半分未満のとき正則化に入る．
距離が `2 lc-r` を超えるか，3 体目までの距離の 0.8 倍を超えたら元の座標に戻す．

## 3. PN の補正の入れ方

PN の加速度（ニュートン以外の部分）$\boldsymbol a^{\rm PN}_a$ を 3 体すべてについて求め，元の座標ではニュートンの加速度に足す．
正則化中は (2.2)，(2.4) の $P$，$\boldsymbol a_i,\boldsymbol a_j,\boldsymbol a_k$ に足す：$P\to P+a^{\rm PN}_i-a^{\rm PN}_j$ など．
(2.2) は $P$ が何であっても成り立つので，この扱いは厳密である．ただし PN の項は $r\to0$ で $1/r^3$ より強く発散するので，
正則化されるのはニュートンの部分だけである．

- 1PN（`--c C`，`--pn-order 1`）：§4 の EIH の式．
- 2PN（`--pn-order 2`）：[`docs/fokker_2pn.md`](fokker_2pn.md) のラグランジアンからの生成コード（`pn::System::pieces` の $a_1$，$a_2$）で
  $\boldsymbol a^{\rm PN}=c^{-2}\boldsymbol a_1+c^{-4}\boldsymbol a_2$．
- 打ち切り（`--pn-limit`，既定 0.05）：ある組で $2(m_a+m_b)/(r_{ab}c^2)$ がこの値を超えたら，PN 展開が成り立たないとして止める．
  PN の方程式を数学的な模型として最後まで積分するときは `--pn-limit 1e30` とする．

## 4. EIH の 1PN 加速度

$\boldsymbol n_{ab}=(\boldsymbol x_a-\boldsymbol x_b)/r_{ab}$ として

$$
\begin{aligned}
c^2\boldsymbol a_a^{\rm 1PN}=&\sum_{b\ne a}\frac{m_b}{r_{ab}^2}\,\boldsymbol n_{ab}\Big[-v_a^2-2v_b^2+4\,\boldsymbol v_a\!\cdot\!\boldsymbol v_b+\tfrac32(\boldsymbol n_{ab}\!\cdot\!\boldsymbol v_b)^2
+\frac{5m_a}{r_{ab}}+\frac{4m_b}{r_{ab}}\\
&\qquad\qquad+\sum_{c\ne a,b}m_c\Big(\frac4{r_{ac}}+\frac1{r_{bc}}-\frac{r_{ab}}{2r_{bc}^2}\,\boldsymbol n_{ab}\!\cdot\!\boldsymbol n_{bc}\Big)\Big]\\
&+\sum_{b\ne a}\frac{m_b}{r_{ab}^2}\,\big[\boldsymbol n_{ab}\!\cdot\!(4\boldsymbol v_a-3\boldsymbol v_b)\big](\boldsymbol v_a-\boldsymbol v_b)
-\frac72\sum_{b\ne a}\sum_{c\ne a,b}\frac{m_bm_c}{r_{ab}r_{bc}^2}\,\boldsymbol n_{bc}.
\end{aligned}\tag{4.1}
$$

これは 1PN の $N$ 体ラグランジアン

$$
L=\sum_a\tfrac12m_av_a^2+\sum_{a<b}\frac{m_am_b}{r_{ab}}
+\frac1{c^2}\Big\{\sum_a\tfrac18m_av_a^4+\sum_{a<b}\frac{m_am_b}{r_{ab}}\Big[\tfrac32(v_a^2+v_b^2)-\tfrac72\boldsymbol v_a\!\cdot\!\boldsymbol v_b
-\tfrac12(\boldsymbol n_{ab}\!\cdot\!\boldsymbol v_a)(\boldsymbol n_{ab}\!\cdot\!\boldsymbol v_b)\Big]
-\tfrac12\sum_a\sum_{b\ne a}\sum_{c\ne a}\frac{m_am_bm_c}{r_{ab}r_{ac}}\Big\}\tag{4.2}
$$

の Euler–Lagrange 方程式を加速度について $c^{-2}$ の 1 次まで解いたものである（$c^{-2}$ の項の中の加速度はニュートンの加速度で置き換える）．

## 5. 微分（dual 数）と FTLE

初期位置 $(x_3,y_3)$ についての微分は，値と 2 つの微分成分を持つ数（[`num_core/dual.rs`](../num_core/dual.rs)）で積分全体を行って求める．
刻み幅の制御と切り替えの判定は値だけで行う．

正則化中は時刻 $t(s)$ も初期値に依存する．ある $s$ での状態 $X$ とその微分から，同じ時刻での微分は

$$\frac{\partial X}{\partial p}\Big|_t=\frac{\partial X}{\partial p}\Big|_s-\frac{\partial t}{\partial p}\Big|_s\,\dot X \tag{5.1}$$

で得られる（`fix_time`）．正則化から元の座標に戻すときと，出力のたびにこの補正をかける．

$\sigma(t)$ を，時刻 $t$ の状態（平面の位置 6 成分と速度 6 成分）の $(x_3,y_3)$ についての $12\times2$ の Jacobi 行列 $J$ の最大特異値とする：

$$\sigma^2=\frac{a+c}2+\sqrt{\Big(\frac{a-c}2\Big)^2+b^2},\qquad J^{\mathsf T}J=\begin{pmatrix}a&b\\b&c\end{pmatrix},\qquad
\mathrm{FTLE}(t)=\frac{\ln\sigma(t)}{t}. \tag{5.2}$$

細かい時間刻みの出力（`--frame-dt`）では，$\ln\sigma$ を積分の各ステップの後で求め，出力時刻へは時間について線形に補間する．

## 6. 数値での確認

| 確認 | 結果 |
|---|---|
| 元の Pythagoras 問題，$t=100$，60 桁の基準解との差 | double-double・許容誤差 $10^{-22}$ で $1\times10^{-10}$，$10^{-26}$ で $6\times10^{-15}$，多倍長 50 桁で一致 |
| ほぼ衝突する点（最接近 $1.4\times10^{-16}$） | 通過後のエネルギー誤差 $1\times10^{-19}$ |
| 正則化つき 1PN と既存の 1PN（`pyth --model 1pn`），$c=3000$，$t=20$ | 差 $1.7\times10^{-18}$ |
| 正則化つき 2PN と既存の 2PN（`pyth --model 2pn`），$c=300$，$t=12$ | 差 $6.7\times10^{-16}$ |
| dual 数の $\ln\sigma$ と，double-double で初期値を $10^{-9}$ ずらした差分（$t=5,10,15,20$，衝突点を含む 3 点） | 4 桁一致 |
| ステップごとの値を補間した $\ln\sigma$ と，出力時刻に刻みを合わせた値（300 点，$t\le40$） | 差の中央値 0.01，最大 0.12 |
| 許容誤差 $10^{-13}$ と $10^{-11}$ の $\ln\sigma$（f64，2000 点，$t=40$） | 差の中央値 0.000，90% 点 0.01 |

## 7. 計算量（f64，微分つき，$t\le40$，1 コア，1 点あたり）

| | ニュートン | 1PN（EIH） | 2PN（生成コード） |
|---|---|---|---|
| 時間 | 約 20 ms | 約 60–100 ms | 約 25 s |

2PN は 1PN の約 400 倍かかる．右辺が約 1.5 万演算の生成コードで，加速度に依存する項のオーダー縮約に Taylor 級数の演算を使うためである．

## 8. 地図の計算と着色（Rust だけで行う）

`pyth_lc --grid 1` は，初期位置の格子を並列に積分し，各出力時刻について次の 4 通りの画像（PPM）を書く．

| 名前 | 内容 |
|---|---|
| `ftle` | $\ln\sigma$（緑，0 から `--vmax`） |
| `pos3` | 質量 3 の位置：重心から見た向きを色相，距離を明るさ |
| `shape` | 三角形の形：形状球上の経度を色相，緯度を明るさ（質量で重みを付けた Jacobi 座標） |
| `pair` | どの 2 体が近いか：$(r_{\min}/r_{ab})^2$ を R（3–4），G（3–5），B（4–5） |

灰色は値のない点（打ち切られた計算）．進捗の報告では，この 4 通りを常に一緒に出す．

- [`sims/three_body/maps_three.sh`](../sims/three_body/maps_three.sh)：ニュートン・1PN・2PN を同じ格子で計算して横に並べる．
- [`sims/three_body/maps_csweep.sh`](../sims/three_body/maps_csweep.sh)：**案（2026-12-09）** 初期位置の格子は固定したまま，1PN の光速 $c$ を大きい値（ニュートンの極限）から
  小さい値へ変えていき，各 $c$ の地図を 1 コマとしてアニメーションにする．1PN の方程式を数学的な模型とみなし，打ち切りなしで積分する．
  32 点おき（68×121 点）で 1 コマ約 8 分（1 コア）なので，100 コマで約 13 コア時間．2PN では 1 コマに約 58 時間かかり，アニメーションは現実的でない．
  実行例はスクリプトの先頭に書いてある．

## 9. 変分方程式を式として導く方式の検討（2026-12-10）

微分 $\delta X=\partial X/\partial p$ は変分方程式 $\delta\dot X=(\partial F/\partial X)\,\delta X$ に従う．dual 数はこれを連鎖律で自動的に計算している．
同じものを先に式として導くと，次のようになる．

- ニュートンの部分：
  $$\delta\ddot{\boldsymbol x}_a=-\sum_{b\ne a}m_b\Big[\frac{\delta\boldsymbol r_{ab}}{r_{ab}^3}-\frac{3\,\boldsymbol r_{ab}(\boldsymbol r_{ab}\!\cdot\!\delta\boldsymbol r_{ab})}{r_{ab}^5}\Big],\qquad \boldsymbol r_{ab}=\boldsymbol x_a-\boldsymbol x_b. \tag{9.1}$$
- 正則化した変数（(2.2)，(2.4) の変分．$\rho=|u|^2$，$\delta\rho=2\,\mathrm{Re}(\bar u\,\delta u)$）：
  $$\delta u''=\frac{\delta h}2u+\frac h2\delta u+\frac{\delta\rho}2\bar uP+\frac\rho2\big(\overline{\delta u}\,P+\bar u\,\delta P\big),\quad
  \delta h'=2\,\mathrm{Re}\big(\overline{(\delta u\,u'+u\,\delta u')}\,P+\overline{u\,u'}\,\delta P\big),\quad \delta t'=\delta\rho, \tag{9.2}$$
  $$\delta\boldsymbol X_c'=\delta\rho\,\boldsymbol V_c+\rho\,\delta\boldsymbol V_c,\qquad \delta\boldsymbol V_c'=\delta\rho\,\boldsymbol A_c+\rho\,\delta\boldsymbol A_c\quad(\boldsymbol x_k,\boldsymbol v_k\ \text{も同様}), \tag{9.3}$$
  ここで $\delta P$，$\delta\boldsymbol A_c$ は加速度の変分で，位置の変分 $\delta r=2u\,\delta u$ と速度の変分 $\delta v=2(\delta u\,u'+u\,\delta u')/\rho-v\,\delta\rho/\rho$ から (9.1) と下の EIH の変分で求まる．
- 1PN（EIH）の加速度の変分：(4.1) を位置と速度で記号的に微分し，2 方向の変分をまとめて計算する Rust のコードを生成した
  （[`lc_scripts/gen_eih_var.py`](lc_scripts/gen_eih_var.py) → `sims/three_body/eih_var_gen.rs`，共通部分式 863 個）．
  dual 数の結果と $10^{-11}$ の相対精度で一致する（単体テスト `eih_variations_equal_dual_numbers`）．

速さの比較（EIH の加速度 1 回，`pyth_lc --bench-eih 1`）：微分なし 93 ns，dual 数 468 ns，生成した式 537 ns．
**生成した式は dual 数より速くならなかった**（約 15% 遅い）．dual 数による計算は，2 方向の微分を求める手数としてすでに最短に近いためである．
このため計算は dual 数のままとし，生成した式は dual 数の結果を独立に確かめる検査として残す．(9.2)，(9.3) は実装していない．
値を並べた比較と，dual 数が速い理由の式による説明は [`dual_vs_symbolic.md`](dual_vs_symbolic.md) にある．
