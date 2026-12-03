# 1PN の力学系：3 つの定式化と保存量

PN 次数を 1 つずつ上げながら，各次数で「どんな力学系か」を整理する．本稿は 1PN．ラグランジアンは [`fokker_2pn.md`](fokker_2pn.md) 式 (5.2) である．

## 1. 各 PN 次数での方程式の型

| 次数 | 運動方程式の型 | 補足 |
|---|---|---|
| Newton，1PN | 2 階の常微分方程式 | ラグランジアンは位置と速度だけの関数 |
| 2PN | 2 階の常微分方程式（オーダー縮約後） | 調和座標のラグランジアンは加速度を含み，Euler–Lagrange 方程式を字義どおりに取ると 4 階になる．PN 展開として意味があるのは，加速度を低次の運動方程式で置き換えた 2 階の系 |
| 2.5PN | 2 階の常微分方程式 | 放射反作用（散逸）．時間局所的 |
| 3PN，3.5PN | 2 階の常微分方程式 | 次元正則化が必要 |
| 4PN | 積分微分方程式 | テイル項が過去の全履歴の積分を含む |

相空間の次元は 3.5PN まで Newton と同じ（$N$ 体で $6N$）である．

## 2. 1PN ラグランジアン

$U_a=\sum_{b\neq a}Gm_b/r_{ab}$ として

$$
L=\sum_a\frac{m_av_a^2}{2}+\frac12\sum_am_aU_a+\frac1{c^2}\Big\{\sum_a\frac{m_av_a^4}8+\sum_a\sum_{b\neq a}\frac{Gm_am_b}{r_{ab}}\Big[\frac32v_a^2-\frac74(v_av_b)-\frac14(n_{ab}v_a)(n_{ab}v_b)\Big]-\frac12\sum_am_aU_a^2\Big\}. \tag{2.1}
$$

正準運動量は

$$
\boldsymbol p_a=\frac{\partial L}{\partial\boldsymbol v_a}=m_a\boldsymbol v_a+\frac1{c^2}\Big\{\frac12m_av_a^2\boldsymbol v_a+\sum_{b\neq a}\frac{Gm_am_b}{r_{ab}}\Big[3\boldsymbol v_a-\frac72\boldsymbol v_b-\frac12\boldsymbol n_{ab}(n_{ab}v_b)\Big]\Big\}. \tag{2.2}
$$

## 3. 3 つの力学系

同じ「1PN」でも，$c^{-4}$ の項をどう切るかで力学系が変わる．3 つとも $\mathcal O(c^{-4})$ の範囲で一致する．

**(A) オーダー縮約した運動方程式（EIH）**．Euler–Lagrange 方程式の $c^{-2}$ の項に現れる加速度を Newton の値で置き換える：$\boldsymbol a_a=\boldsymbol a_a^{\rm N}+c^{-2}\boldsymbol a_a^{(1)}(y,v)$．[`2pn_derivation.md`](2pn_derivation.md) 式 (6.3) で，陽な常微分方程式である．厳密な保存量はない（エネルギーは $c^{-4}$ の誤差で保存）．

**(B) ラグランジアン (2.1) の Euler–Lagrange 方程式を厳密に解く系**．

$$
M(y,v)\,\boldsymbol a=\boldsymbol F(y,v),\qquad M_{ai,bj}=\frac{\partial^2L}{\partial v_a^i\partial v_b^j},\qquad F_{ai}=\frac{\partial L}{\partial y_a^i}-\frac{\partial^2L}{\partial v_a^i\partial y_b^j}v_b^j. \tag{3.1}
$$

質量行列 $M$ の対角ブロックは $m_a[(1+\frac{v_a^2}{2c^2}+\frac{3U_a}{c^2})\delta_{ij}+\frac{v_a^iv_a^j}{c^2}]$，非対角ブロックは $-\frac{Gm_am_b}{c^2r_{ab}}[\frac72\delta_{ij}+\frac12n_{ab}^in_{ab}^j]$．$M$ が正則である限り，正則なラグランジュ系である．

**(C) ハミルトニアンの正準方程式**．(2.1) を $c^{-2}$ の 1 次で Legendre 変換する（$H_2=-L_2|_{v=p/m}$）：

$$
H=\sum_a\frac{p_a^2}{2m_a}-\frac12\sum_am_aU_a+\frac1{c^2}\Big\{-\sum_a\frac{p_a^4}{8m_a^3}-\sum_a\sum_{b\neq a}\frac{Gm_am_b}{r_{ab}}\Big[\frac{3p_a^2}{2m_a^2}-\frac{7(p_ap_b)}{4m_am_b}-\frac{(n_{ab}p_a)(n_{ab}p_b)}{4m_am_b}\Big]+\frac12\sum_am_aU_a^2\Big\}. \tag{3.2}
$$

運動量の多項式で書けるハミルトン系で，シンプレクティック構造をもつ．運動エネルギー $-p^4/(8m^3c^2)$ は下に有界でなく，$p>\sqrt{2/3}\,mc$ では速度 $\partial H/\partial p$ が $p$ とともに減少に転じる．

## 4. 保存量

(2.1) は時間並進・空間並進・回転について厳密に不変なので，系 (B) では Noether の定理から次が厳密に保存する：

$$
E=\sum_a\boldsymbol v_a\cdot\boldsymbol p_a-L,\qquad \boldsymbol P=\sum_a\boldsymbol p_a,\qquad \boldsymbol J=\sum_a\boldsymbol y_a\times\boldsymbol p_a. \tag{4.1}
$$

$$
E=\sum_a\frac{m_av_a^2}2-\frac12\sum_am_aU_a+\frac1{c^2}\Big\{\sum_a\frac38m_av_a^4+\sum_a\sum_{b\neq a}\frac{Gm_am_b}{r_{ab}}\Big[\frac32v_a^2-\frac74(v_av_b)-\frac14(n_{ab}v_a)(n_{ab}v_b)\Big]+\frac12\sum_am_aU_a^2\Big\}. \tag{4.2}
$$

（Portegies Zwart et al. (2022) の式 (5)，(6) と一致する．）

Lorentz ブーストについては，(2.1) は $\mathcal O(c^{-4})$ の誤差でしか不変でない．対応する重心積分

$$
\boldsymbol K=\boldsymbol G-\boldsymbol Pt,\qquad \boldsymbol G=\sum_am_a\boldsymbol y_a\Big[1+\frac1{c^2}\Big(\frac{v_a^2}2-\frac{U_a}2\Big)\Big] \tag{4.3}
$$

は $\mathcal O(c^{-4})$ の精度でしか保存しない．すなわち，打ち切った 1PN の系 (B) の厳密な第一積分は 7 個（$E,\boldsymbol P,\boldsymbol J$）で，Newton（Galilei 群）や厳密な相対論（Poincaré 群）の 10 個より少ない．系 (C) も同様に $H,\boldsymbol P,\boldsymbol J$ が厳密に保存する．

数値確認（[`check_noether_1pn.py`](../sims/three_body/check_noether_1pn.py)，質量 3・4・5，ランダムな初期条件，$t\le3$）：

| $c$ | $E$ | $\boldsymbol P$ | $\boldsymbol J$ | $\boldsymbol G-\boldsymbol Pt$ |
|---|---|---|---|---|
| 10 | $4.5\times10^{-12}$ | $1.7\times10^{-13}$ | $2.3\times10^{-12}$ | $9.5\times10^{-2}$ |
| 20 | $7.2\times10^{-12}$ | $1.4\times10^{-13}$ | $4.4\times10^{-12}$ | $8.2\times10^{-3}$ |
| 40 | $4.4\times10^{-12}$ | $8.0\times10^{-15}$ | $4.9\times10^{-12}$ | $5.4\times10^{-4}$ |
| 80 | $4.5\times10^{-12}$ | $8.0\times10^{-15}$ | $4.9\times10^{-12}$ | $3.5\times10^{-5}$ |

（数値は変動の最大値．$\boldsymbol G-\boldsymbol Pt$ は $c$ を 2 倍にすると約 1/16．）

## 5. ピタゴラス 3 体問題での比較

$G=1$，質量 3・4・5 を 3-4-5 三角形の頂点に静止状態で置く．$t\le10$，$c=1000,300,100,30$．図：[`pyth_1pn_systems.png`](../sims/three_body/fig/pyth_1pn_systems.png)．

| $c$ | (A) のエネルギー変動 | (B) | (C) | 観察 |
|---|---|---|---|---|
| 1000 | $2.5\times10^{-3}$ | $9\times10^{-11}$ | $8\times10^{-11}$ | 3 つの軌道はほぼ重なる（位置の差 $\sim10^{-4}$） |
| 300 | $7\times10^{-2}$ | $8\times10^{-11}$ | $1\times10^{-10}$ | 位置の差 $\sim10^{-2}$–$10^{-1}$ |
| 100 | 15 | $1\times10^{-10}$ | $6\times10^{-9}$ | 最初の近接遭遇（$t\approx1.9$）で 3 つが分かれる．(C) は粒子が $v/c\approx3$ で飛び去る |
| 30 | 33 | $7\times10^{-11}$ | $1\times10^{-9}$ | 同上 |

- 3 つの系の差は近接遭遇の瞬間に段差状に増える．(A) のエネルギーもそこで跳ぶ．
- (C) の飛び去りは，運動エネルギー $-p^4/(8m^3c^2)$ が下に有界でないことによる（$p>\sqrt{2/3}\,mc$ の領域に入る）．
- (B) は $c=30$ でも質量行列が正則なまま $t=10$ まで積分できた．

系どうしの差は「1PN の打ち切り誤差」の直接の指標になる．差が Newton からのずれと同程度になったら，その $c$ と軌道では 1PN 自体が信頼できない．
