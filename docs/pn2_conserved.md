# 2PN の保存量：エネルギー・運動量・角運動量・重心

調和ゲージの Fokker ラグランジアン（[`fokker_2pn.md`](fokker_2pn.md) 式 (5.1)）

$$
L=L^{(0)}+\frac1{c^2}L^{(2)}+\frac1{c^4}L^{(4)}(y,v,a)
$$

から，Poincaré 群の 10 個の生成子に対応する量 $E,\boldsymbol P,\boldsymbol J,\boldsymbol K$ を作る．1PN については [`pn1_dynamics.md`](pn1_dynamics.md) §4．

記号：$\boldsymbol y_a,\boldsymbol v_a,\boldsymbol a_a$ は粒子 $a$ の位置・速度・加速度，$r_{ab}=|\boldsymbol y_a-\boldsymbol y_b|$，$\boldsymbol n_{ab}=(\boldsymbol y_a-\boldsymbol y_b)/r_{ab}$，$U_a=\sum_{b\neq a}Gm_b/r_{ab}$，$(n_{ab}v_a)=\boldsymbol n_{ab}\cdot\boldsymbol v_a$ など．

## 1. 加速度を含むラグランジアンの Noether 量

$L^{(4)}$ は加速度を 2 次まで含む．$L(y,v,a)$ に対して

$$
\boldsymbol q_a=\frac{\partial L}{\partial\boldsymbol a_a},\qquad
\boldsymbol p_a=\frac{\partial L}{\partial\boldsymbol v_a}-\frac{d\boldsymbol q_a}{dt} \tag{1.1}
$$

と置くと，一般化された Euler–Lagrange 方程式 $\partial L/\partial y_a-\frac d{dt}\partial L/\partial v_a+\frac{d^2}{dt^2}\partial L/\partial a_a=0$ は

$$
\frac{d\boldsymbol p_a}{dt}=\frac{\partial L}{\partial\boldsymbol y_a} \tag{1.2}
$$

と書ける（Ostrogradsky の運動量）．次の 3 つを定義する：

$$
E=\sum_a(\boldsymbol v_a\cdot\boldsymbol p_a+\boldsymbol a_a\cdot\boldsymbol q_a)-L,\qquad
\boldsymbol P=\sum_a\boldsymbol p_a,\qquad
\boldsymbol J=\sum_a(\boldsymbol y_a\times\boldsymbol p_a+\boldsymbol v_a\times\boldsymbol q_a). \tag{1.3}
$$

**エネルギー**．$L$ が $t$ を陽に含まないので $\dot L=\sum_a(\partial_{y_a}L\cdot v_a+\partial_{v_a}L\cdot a_a+q_a\cdot\dot a_a)$．したがって

$$
\dot E=\sum_a\big[a_a\cdot p_a+v_a\cdot\dot p_a+\dot a_a\cdot q_a+a_a\cdot\dot q_a\big]-\dot L
=\sum_a\Big[a_a\cdot\Big(p_a+\dot q_a-\frac{\partial L}{\partial v_a}\Big)+v_a\cdot\Big(\dot p_a-\frac{\partial L}{\partial y_a}\Big)\Big]=0 .
$$

第 1 の括弧は (1.1)，第 2 の括弧は (1.2) で消える．

**運動量**．並進不変性 $L(y+\epsilon,v,a)=L(y,v,a)$ から $\sum_a\partial L/\partial\boldsymbol y_a=0$．(1.2) を $a$ について足して $\dot{\boldsymbol P}=0$．

**角運動量**．回転不変性から $\sum_a(\boldsymbol y_a\times\partial_{y_a}L+\boldsymbol v_a\times\partial_{v_a}L+\boldsymbol a_a\times\boldsymbol q_a)=0$．一方

$$
\dot{\boldsymbol J}=\sum_a\big[v_a\times p_a+y_a\times\dot p_a+a_a\times q_a+v_a\times\dot q_a\big]
=\sum_a\Big[y_a\times\frac{\partial L}{\partial y_a}+v_a\times\frac{\partial L}{\partial v_a}+a_a\times q_a\Big]=0 .
$$

（$v_a\times(p_a+\dot q_a)=v_a\times\partial_{v_a}L$ を使った．）

**オーダー縮約との関係**．実際に積分するのは，加速度を低次の運動方程式で置き換えた 2 階の系

$$
\boldsymbol a_a=\boldsymbol a_a^{\rm N}(y)+\frac1{c^2}\boldsymbol a_a^{(1)}(y,v)+\frac1{c^4}\boldsymbol a_a^{(2)}(y,v) \tag{1.4}
$$

である．$\boldsymbol q_a=\mathcal O(c^{-4})$ なので，(1.1)，(1.3) の中の加速度とその時間微分を Newton の値 $\boldsymbol a^{\rm N}$，$\dot{\boldsymbol a}^{\rm N}=(v\cdot\partial_y)\boldsymbol a^{\rm N}$ で置き換えても $\mathcal O(c^{-6})$ しか変わらない．こうして $E,\boldsymbol P,\boldsymbol J$ は $(y,v)$ の関数になり，(1.4) の流れに沿って

$$
\frac{dE}{dt},\ \frac{d\boldsymbol P}{dt},\ \frac{d\boldsymbol J}{dt}=\mathcal O(c^{-6}) \tag{1.5}
$$

である．厳密な保存ではなく，打ち切り次数までの保存である（1PN の系 (A) と同じ事情）．

次数ごとに書くと，$D_{\rm N}=\sum_b(\boldsymbol v_b\cdot\partial_{y_b}+\boldsymbol a_b^{\rm N}\cdot\partial_{v_b}+\dot{\boldsymbol a}_b^{\rm N}\cdot\partial_{a_b})$ として

$$
\boldsymbol p_a=m_a\boldsymbol v_a+\frac1{c^2}\frac{\partial L^{(2)}}{\partial\boldsymbol v_a}+\frac1{c^4}\Big[\frac{\partial L^{(4)}}{\partial\boldsymbol v_a}-D_{\rm N}\frac{\partial L^{(4)}}{\partial\boldsymbol a_a}\Big]_{a=a^{\rm N}},\qquad
E^{(4)}=\Big[\sum_a(\boldsymbol v_a\cdot\boldsymbol p_a^{(4)}+\boldsymbol a_a^{\rm N}\cdot\boldsymbol q_a^{(4)})-L^{(4)}\Big]_{a=a^{\rm N}}. \tag{1.6}
$$

## 2. 2 体のエネルギー

(1.6) を 2 体で書き下すと（[`fitE2.py`](../sims/three_body/fitE2.py)：$E^{(4)}$ を自動微分で評価し，下の 21 個の単項式で最小二乗，残差 $4\times10^{-13}$）

$$
\begin{aligned}
E^{(4)}=\sum_{a}\Big\{&\frac5{16}m_av_a^6
+\frac{Gm_am_b}{r}\Big[\frac38(nv_a)^3(nv_b)+\frac3{16}(nv_a)^2(nv_b)^2-\frac98(nv_a)(nv_b)v_a^2-\frac{13}8(nv_b)^2v_a^2+\frac{21}8v_a^4\\
&\qquad+\frac{13}8(nv_a)^2(v_av_b)+\frac34(nv_a)(nv_b)(v_av_b)-\frac{55}8v_a^2(v_av_b)+\frac{17}8(v_av_b)^2+\frac{31}{16}v_a^2v_b^2\Big]\\
&+\frac{G^2m_a^2m_b}{r^2}\Big[\frac{29}4(nv_a)^2-\frac{13}4(nv_a)(nv_b)+\frac12(nv_b)^2-\frac32v_a^2+\frac74v_b^2\Big]
-\frac{G^3m_a^3m_b}{2r^3}-\frac{19G^3m_a^2m_b^2}{8r^3}\Big\}.
\end{aligned} \tag{2.1}
$$

ここで $b$ は $a$ でない方の粒子，$r=r_{12}$，$\boldsymbol n=\boldsymbol n_{ab}$．

これは Blanchet, *Living Rev. Relativ.* **17**, 2 (2014)（[arXiv:1310.1528](https://arxiv.org/abs/1310.1528)）の式 (205) の 2PN 部分と全係数が一致する．ただし，この作業環境から論文を直接開けないため，照合は記憶している式に対するものである．

$N=3$ では (1.6) を自動微分でそのまま評価する（[`noether_2pn.py`](../sims/three_body/noether_2pn.py)）．

## 3. ブーストと重心積分

Newton 力学では Galilei ブーストに対応して $\boldsymbol K=\sum_am_a\boldsymbol y_a-\boldsymbol Pt$ が保存する．PN では Lorentz ブースト

$$
\delta\boldsymbol y_a=-\boldsymbol wt+\frac1{c^2}(\boldsymbol w\cdot\boldsymbol y_a)\boldsymbol v_a
$$

のもとで作用が不変（[`fokker_2pn.md`](fokker_2pn.md) §7 で $\mathcal O(c^{-6})$ の誤差まで数値確認）であることから，

$$
\boldsymbol K=\boldsymbol G-\boldsymbol Pt,\qquad \frac{d\boldsymbol G}{dt}=\boldsymbol P+\mathcal O(c^{-6}) \tag{3.1}
$$

を満たす $\boldsymbol G(y,v)$ が存在する．本稿では $\boldsymbol G$ を (3.1) の解として直接決めた．$\boldsymbol G=\sum_am_a\boldsymbol y_a+c^{-2}\boldsymbol G^{(2)}+c^{-4}\boldsymbol G^{(4)}$ と置く．(1.4) の流れに沿った時間微分は，$(y,v)$ の関数に対して

$$
\frac d{dt}=D_{\rm N}+\frac1{c^2}D_1+\frac1{c^4}D_2,\qquad D_{\rm N}=\sum_b(\boldsymbol v_b\cdot\partial_{y_b}+\boldsymbol a_b^{\rm N}\cdot\partial_{v_b}),\quad D_k=\sum_b\boldsymbol a_b^{(k)}\cdot\partial_{v_b}
$$

と分かれる．$\sum_am_a\boldsymbol y_a$ は速度を含まないので $D_k$ で消え，(3.1) は次数ごとに

$$
c^0:\ \sum_am_a\boldsymbol v_a=\boldsymbol P^{(0)},\qquad
c^{-2}:\ D_{\rm N}\boldsymbol G^{(2)}=\boldsymbol P^{(2)},\qquad
c^{-4}:\ D_{\rm N}\boldsymbol G^{(4)}+D_1\boldsymbol G^{(2)}=\boldsymbol P^{(4)} \tag{3.2}
$$

となる．

決め方：

1. 速度を含む部分は，次元と対称性で許される単項式の線形結合を仮定し，(3.2) を乱数点で課して係数を最小二乗で決める（2 体，[`conserved_2pn.py`](../sims/three_body/conserved_2pn.py)）．係数はすべて分母 8 以下の有理数に $10^{-10}$ の精度で一致した．
2. 速度によらない部分 $\boldsymbol{\mathcal G}(y)$ は，(3.2) から 1. の寄与を引いた残り $\boldsymbol R(y,v)$ が $v$ について 1 次（$\boldsymbol R=-(v\cdot\partial_y)\boldsymbol{\mathcal G}$）であること，および $\boldsymbol{\mathcal G}$ が $y$ について $-1$ 次同次であること（Euler の関係 $(y\cdot\partial_y)\boldsymbol{\mathcal G}=-\boldsymbol{\mathcal G}$）から，$\boldsymbol{\mathcal G}(y)=\boldsymbol R(y,v{=}y)$ と求まる（[`conserved_2pn_b.py`](../sims/three_body/conserved_2pn_b.py)）．
3. 3 体部分は $G^2m_1m_2m_3\sum_af_a\boldsymbol y_a$ の形に分解して係数 $f_a$ を取り出し，3 辺の長さの有理関数で当てはめる（[`fitG3b.py`](../sims/three_body/fitG3b.py)，残差 $3\times10^{-11}$）．

## 4. 重心の陽な表式

$$
\boldsymbol G=\sum_am_a\boldsymbol y_a\Big[1+\frac1{c^2}\Big(\frac{v_a^2}2-\frac{U_a}2\Big)+\frac1{c^4}w_a\Big]
-\frac7{4c^4}\sum_a\sum_{b\neq a}Gm_am_b\big[(n_{ab}v_a)+(n_{ab}v_b)\big]\boldsymbol v_a , \tag{4.1}
$$

$$
\begin{aligned}
w_a=\ &\frac38v_a^4+\sum_{b\neq a}\frac{Gm_b}{r_{ab}}\Big[\frac{19}8v_a^2-\frac78v_b^2-\frac74(v_av_b)-\frac18(n_{ab}v_a)^2-\frac14(n_{ab}v_a)(n_{ab}v_b)+\frac18(n_{ab}v_b)^2\Big]\\
&+\sum_{b\neq a}\frac{G^2m_b}{r_{ab}^2}\Big(-\frac54m_a+\frac74m_b\Big)
+\sum_{\substack{b<c\\ b,c\neq a}}G^2m_bm_c\,f(r_{ab},r_{ac};r_{bc}),
\end{aligned} \tag{4.2}
$$

$$
f(x,y;z)=\frac{9(x+y)}{16xyz}-\frac{(x-y)^2(x+y)}{16xyz^3}+\frac{z^2(x^2+y^2)}{16x^3y^3}-\frac{15z(x^3+y^3)}{8x^3y^3}+\frac{29x^4-2x^2y^2+29y^4}{16x^3y^3}. \tag{4.3}
$$

$f$ は三角形 $abc$ の 3 辺の長さの有理関数で，$a$ から出る 2 辺 $x,y$ について対称．通分すると $f=N_G/(xyz)^3$，

$$
16N_G=-x^5y^2+x^4y^3+x^3y^4-x^2y^5+29(x^4+y^4)z^3+9x^2y^2(x+y)z^2-30(x^3+y^3)z^4-2x^2y^2z^3+(x^2+y^2)z^5 .
$$

2 体の部分（(4.2) の最後の項を除いたもの）は de Andrade, Blanchet & Faye, *Class. Quantum Grav.* **18**, 753 (2001)（[arXiv:gr-qc/0011063](https://arxiv.org/abs/gr-qc/0011063)）の式 (4.5) と一致する（照合は記憶している式に対するもの）．3 体項 (4.3) は本稿で数値的に同定した式で，解析的な導出はまだ行っていない．

$\boldsymbol G^{(4)}$ の速度によらない部分は $G^2\times$（質量 3 個）なので，関与する粒子は高々 3 個である．したがって (4.1)–(4.3) は一般の $N$ で成り立つ形をしているが，確認したのは $N=2,3$ である．

**直接の確認**（[`check_G_explicit.py`](../sims/three_body/check_G_explicit.py)，$N=3$，質量 3・4・5，乱数点）：(3.2) の残差は $c^{-2}$ で $5\times10^{-14}$，$c^{-4}$ で $7\times10^{-13}$（$\boldsymbol p^{(4)}$ の大きさ $\sim2\times10^2$）．

### 4.1 構造：$\boldsymbol G$ の「質量」はエネルギー

(4.1) の $\boldsymbol y_a$ の係数を足すと

$$
\sum_am_a\Big(\frac{v_a^2}2-\frac{U_a}2\Big)=E^{(0)},\qquad \sum_am_aw_a=E^{(2)} \tag{4.4}
$$

となる（$E^{(2)}$ は [`pn1_dynamics.md`](pn1_dynamics.md) 式 (4.2) の $c^{-2}$ の係数）．確認：

- $v^4$：$\frac38m_av_a^4$．
- $G^1$：対 $(a,b)$ の 2 つの順序を足すと $v_a^2$ の係数は $\frac{19}8-\frac78=\frac32$，$(v_av_b)$ は $-\frac74$，$(n_{ab}v_a)(n_{ab}v_b)$ は $-\frac14$，$(n_{ab}v_a)^2$ は $-\frac18+\frac18=0$．
- $G^2$ の 2 体項：$m_am_b[(-\frac54m_a+\frac74m_b)+(-\frac54m_b+\frac74m_a)]=\frac12m_am_b(m_a+m_b)$．これは $\frac12\sum_am_aU_a^2$ の $b=c$ の部分に等しい．
- $G^2$ の 3 体項：$\frac12\sum_am_aU_a^2$ の $b\neq c$ の部分は $G^2m_1m_2m_3\sum_a1/(r_{ab}r_{ac})$．(4.3) は恒等式
$$
f(x,y;z)+f(x,z;y)+f(y,z;x)=\frac1{xy}+\frac1{xz}+\frac1{yz}
$$
を満たす（sympy で厳密に確認）．

(4.4) は並進 $\boldsymbol y_a\to\boldsymbol y_a+\boldsymbol\epsilon$ のもとで $\boldsymbol G\to\boldsymbol G+(M+E/c^2)\boldsymbol\epsilon$（$M=\sum m_a$）となることを意味する．$\boldsymbol P$ は並進不変なので，(3.1) から $\boldsymbol\epsilon$ の係数は保存量でなければならず，それが全質量エネルギー $M+E/c^2$ になっている．重心の位置は $\boldsymbol X=\boldsymbol G/(M+E/c^2)$，その速度は $\boldsymbol P/(M+E/c^2)$ である．

## 5. 数値確認

### 5.1 乱数の初期条件（$N=3$，質量 3・4・5，$t\le3$）

(1.4) を DOP853（相対許容誤差 $10^{-13}$）で積分し，各量の初期値からのずれの最大値を取る（[`noether_2pn.py`](../sims/three_body/noether_2pn.py)）．

| $c$ | $E$ | $\boldsymbol P$ | $\boldsymbol J$ | $\boldsymbol G-\boldsymbol Pt$ |
|---|---|---|---|---|
| 10 | $5.2\times10^{-1}$ | $3.0\times10^{-2}$ | $7.4\times10^{-2}$ | $8.0\times10^{-2}$ |
| 20 | $4.1\times10^{-4}$ | $2.4\times10^{-4}$ | $8.9\times10^{-4}$ | $4.4\times10^{-4}$ |
| 40 | $1.2\times10^{-5}$ | $3.9\times10^{-6}$ | $1.2\times10^{-5}$ | $6.4\times10^{-6}$ |
| 80 | $2.7\times10^{-7}$ | $6.0\times10^{-8}$ | $1.9\times10^{-7}$ | $9.8\times10^{-8}$ |
| 160 | $4.5\times10^{-9}$ | | | |
| 320 | $7.4\times10^{-11}$ | | | |

$c$ を 2 倍にしたときの比は，$\boldsymbol P$ で 123，63，64，$\boldsymbol J$ で 83，76，63，$\boldsymbol G-\boldsymbol Pt$ で 181，69，65，$E$ で 1275，34，45，60，61．$c$ が大きい側で $2^6=64$ に近づき，(1.5) と (3.1) の $\mathcal O(c^{-6})$ と合う．$E$ は収束が遅く，$c\gtrsim80$ で漸近域に入る．

### 5.2 ピタゴラス 3 体問題（$G=1$，$t\le4$）

図：`sims/three_body/fig/pyth_2pn_noether.png`（[`pyth_noether_2pn.py`](../sims/three_body/pyth_noether_2pn.py) と [`plot_noether_2pn.py`](../sims/three_body/plot_noether_2pn.py) で生成．このリポジトリの `.gitignore` は `*.png` を除外しているので，画像ファイル自体は含まれない）．

| $c$ | 最初の近接遭遇の最小距離 | $E$ | $\boldsymbol P$ | $\boldsymbol J$ | $\boldsymbol K$ |
|---|---|---|---|---|---|
| Newton | 0.0206 | – | – | – | – |
| 800 | 0.0195 | $8.5\times10^{-6}$ | $6.3\times10^{-7}$ | $9.1\times10^{-7}$ | $1.2\times10^{-6}$ |
| 400 | 0.0165 | $9.9\times10^{-4}$ | $4.1\times10^{-5}$ | $6.2\times10^{-5}$ | $7.8\times10^{-5}$ |
| 200 | 0.0092 | $3.1\times10^{-1}$ | $2.7\times10^{-3}$ | $4.9\times10^{-3}$ | $5.1\times10^{-3}$ |
| 100 | 0.0078 | $2.3$ | $2.2\times10^{-1}$ | $3.7\times10^{-1}$ | $4.1\times10^{-1}$ |

- ずれはほぼすべて最初の近接遭遇（$t\approx1.88$，質量 4 と 5）で生じ，その前後では一定である．
- $\boldsymbol P$ と $\boldsymbol K$ は $c=200\to400\to800$ で 1/65 ずつ減る．$E$ は 1/309，1/117 で，この範囲ではまだ $c^{-6}$ の漸近域に入っていない．遭遇の深さ自体が $c$ によって変わる（最小距離が 0.0206 から 0.0078 まで縮む）ためである．
- $c=100$ は 2 回目の近接遭遇（$t=3.77$）で速さが $c$ を超えたので打ち切った．

### 5.3 ピタゴラス配置の重心

静止状態では $\boldsymbol P=\boldsymbol J=0$（$\boldsymbol p_a$ は速度について奇）．重心は (4.1) から

$$
\boldsymbol G=\frac1{c^2}\Big(\frac{47}{60},\frac{31}{60}\Big)+\frac1{c^4}\Big(-\frac{3763}{200},\frac{2621}{80}\Big),\qquad E=-\frac{769}{60}+\frac{2743}{100c^2}+\mathcal O(c^{-4}) .
$$

Newton の重心 $\sum m_a\boldsymbol y_a/M$ は原点にあるが，PN の重心 $\boldsymbol X=\boldsymbol G/(M+E/c^2)$ は原点から $\mathcal O(c^{-2})$ だけずれた点にあり，$\boldsymbol P=0$ なのでそこに留まる．運動中は $\sum m_a\boldsymbol y_a$ の方が $\mathcal O(c^{-2})$ で動く．

## 6. まとめ

| 量 | 対称性 | 定義 | 陽な表式 |
|---|---|---|---|
| $E$ | 時間並進 | (1.3)，(1.6) | 2 体：(2.1)．3 体：自動微分で評価 |
| $\boldsymbol P$ | 空間並進 | (1.3)，(1.6) | $\boldsymbol P=d\boldsymbol G/dt$ |
| $\boldsymbol J$ | 回転 | (1.3) | 自動微分で評価 |
| $\boldsymbol K=\boldsymbol G-\boldsymbol Pt$ | Lorentz ブースト | (3.1) | (4.1)–(4.3)，$N\le3$ で確認 |

10 個とも，オーダー縮約した 2PN の流れ (1.4) に沿って $\mathcal O(c^{-6})$ の精度で保存する．

未了：(4.3) の解析的導出，$\boldsymbol P$・$\boldsymbol J$ の 3 体での陽な表式．
