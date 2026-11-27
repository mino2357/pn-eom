# Einstein 方程式から 2PN 運動方程式へ（調和座標）

本稿は，Einstein 方程式から出発して，調和座標における点質量系の運動方程式を 2PN（相対 $\mathcal{O}(c^{-4})$）まで導出する．
到達点と検証状況は次の通りである．

| 段階 | 対象 | 結果 | 検証 |
|---|---|---|---|
| §2 | Einstein 方程式 → 緩和方程式 | 厳密（近似なし） | Landau–Lifshitz 恒等式をランダム計量で厳密有理演算により全 16 成分検証 |
| §3 | 2PN 計量（一般の物質） | $g_{00}$ を $\mathcal{O}(c^{-6})$，$g_{0i}$ を $\mathcal{O}(c^{-5})$，$g_{ij}$ を $\mathcal{O}(c^{-4})$ まで | $\Lambda^{\alpha\beta}$ の展開を計算機代数で項ごとに確認 |
| §4 | ポテンシャルで書いた運動方程式 | 任意の $N$ で成立 | 計算機代数 |
| §6 | $N$ 体 1PN | Portegies Zwart et al. (2022) 式 (4)（EIH 方程式）を再現 | $N=4$ のランダム配置で差 $10^{-16}$ |
| §7 | 2 体 2PN | 調和座標の 2PN 運動方程式 | Blanchet の Living Review の式 (203)（arXiv:1310.1528v6 では式 (339)）と記号的に完全一致．v6 の原文と照合済み |

$N\ge 3$ の 2PN（3 体以上の交差項）は §9 で必要な追加計算を整理する．
検証に用いたスクリプトは [`docs/pn2_scripts/`](pn2_scripts/) にある．

---

## 1. 規約

- 計量符号 $(-,+,+,+)$，座標 $x^\mu=(x^0,x^i)=(ct,\boldsymbol{x})$．ギリシャ添字は $0..3$，ラテン添字は $1..3$ で，繰り返し添字は和をとる（空間添字の上下は区別しない）．
- $\partial_0 = c^{-1}\partial_t$．平坦な d'Alembertian は $\Box := \eta^{\mu\nu}\partial_\mu\partial_\nu = \Delta - c^{-2}\partial_t^2$．
- Einstein 方程式は $G^{\mu\nu} = \dfrac{8\pi G}{c^4}T^{\mu\nu}$．$g:=\det(g_{\mu\nu})<0$．
- $\mathcal{O}(c^{-n})$ は「$c^{-n}$ 以上の高次」を表す．PN 次数は相対的な $c^{-2}$ の冪で数える（1PN $=c^{-2}$，2PN $=c^{-4}$）．
- 2 体では $\boldsymbol{r}_{12}=\boldsymbol{y}_1-\boldsymbol{y}_2$，$r_{12}=|\boldsymbol{r}_{12}|$，$\boldsymbol{n}_{12}=\boldsymbol{r}_{12}/r_{12}$，$\boldsymbol{v}_{12}=\boldsymbol{v}_1-\boldsymbol{v}_2$，$(n_{12}v_1)=\boldsymbol{n}_{12}\cdot\boldsymbol{v}_1$，$(v_1v_2)=\boldsymbol{v}_1\cdot\boldsymbol{v}_2$ などと書く．場の点 $\boldsymbol{x}$ から粒子 $a$ への距離を $r_a=|\boldsymbol{x}-\boldsymbol{y}_a|$，$\boldsymbol{n}_a=(\boldsymbol{x}-\boldsymbol{y}_a)/r_a$ とする．

---

## 2. Einstein 方程式の緩和形式（厳密）

### 2.1 Gothic 計量と Landau–Lifshitz 恒等式

Gothic 計量と，その Minkowski からのずれを

$$
\mathfrak{g}^{\alpha\beta} := \sqrt{-g}\,g^{\alpha\beta},\qquad h^{\alpha\beta} := \mathfrak{g}^{\alpha\beta}-\eta^{\alpha\beta}
$$

で定義する．$\det(\mathfrak{g}^{\alpha\beta}) = (\sqrt{-g})^4\det(g^{\alpha\beta}) = g^2\cdot g^{-1} = g$ なので，$-g = -\det(\eta+h)$ であり，$h$ から $g_{\mu\nu}$ が一意に復元できる．

Riemann テンソルと同じ対称性をもつ

$$
H^{\alpha\mu\beta\nu} := \mathfrak{g}^{\alpha\beta}\mathfrak{g}^{\mu\nu}-\mathfrak{g}^{\alpha\nu}\mathfrak{g}^{\beta\mu}
$$

を導入すると，**任意の計量について**次の恒等式（Landau–Lifshitz, *The Classical Theory of Fields*, §96）が成り立つ：

$$
\partial_\mu\partial_\nu H^{\alpha\mu\beta\nu} = 2(-g)\,G^{\alpha\beta} + \frac{16\pi G}{c^4}(-g)\,t_\mathrm{LL}^{\alpha\beta}. \tag{2.1}
$$

ここで Landau–Lifshitz 擬テンソルは（Poisson & Will, *Gravity*, 2014, 式 (6.5)）

$$
\begin{aligned}
\frac{16\pi G}{c^4}(-g)\,t_\mathrm{LL}^{\alpha\beta} ={}&
\partial_\lambda\mathfrak{g}^{\alpha\beta}\,\partial_\mu\mathfrak{g}^{\lambda\mu}
-\partial_\lambda\mathfrak{g}^{\alpha\lambda}\,\partial_\mu\mathfrak{g}^{\beta\mu}
+\tfrac12 g^{\alpha\beta}g_{\lambda\mu}\,\partial_\rho\mathfrak{g}^{\lambda\nu}\,\partial_\nu\mathfrak{g}^{\mu\rho}\\
&-g^{\alpha\lambda}g_{\mu\nu}\,\partial_\rho\mathfrak{g}^{\beta\nu}\,\partial_\lambda\mathfrak{g}^{\mu\rho}
-g^{\beta\lambda}g_{\mu\nu}\,\partial_\rho\mathfrak{g}^{\alpha\nu}\,\partial_\lambda\mathfrak{g}^{\mu\rho}
+g_{\lambda\mu}g^{\nu\rho}\,\partial_\nu\mathfrak{g}^{\alpha\lambda}\,\partial_\rho\mathfrak{g}^{\beta\mu}\\
&+\tfrac18\left(2g^{\alpha\lambda}g^{\beta\mu}-g^{\alpha\beta}g^{\lambda\mu}\right)\left(2g_{\nu\rho}g_{\sigma\tau}-g_{\rho\sigma}g_{\nu\tau}\right)\partial_\lambda\mathfrak{g}^{\nu\tau}\,\partial_\mu\mathfrak{g}^{\rho\sigma}.
\end{aligned}\tag{2.2}
$$

**(2.1) の構造の導出．** 点 $P$ で局所慣性座標（$g_{\mu\nu}(P)=\eta_{\mu\nu}$，$\partial_\lambda g_{\mu\nu}(P)=0$）をとる．このとき $\partial_\lambda\mathfrak{g}^{\alpha\beta}(P)=0$ なので (2.2) は $P$ で 0 になり，(2.1) は

$$
\partial_\mu\partial_\nu H^{\alpha\mu\beta\nu}\big|_P = 2G^{\alpha\beta}\big|_P
$$

を主張する．これを確かめる．$P$ では $\partial_\mu\partial_\nu\sqrt{-g} = \tfrac12\eta^{\rho\sigma}\partial_\mu\partial_\nu g_{\rho\sigma}$，$\partial_\mu\partial_\nu g^{\alpha\beta} = -\eta^{\alpha\rho}\eta^{\beta\sigma}\partial_\mu\partial_\nu g_{\rho\sigma}$ であるから，$\gamma := \eta^{\rho\sigma}g_{\rho\sigma}$ と書くと

$$
\partial_\mu\partial_\nu\mathfrak{g}^{\alpha\beta}\big|_P = \tfrac12\eta^{\alpha\beta}\partial_\mu\partial_\nu\gamma - \partial_\mu\partial_\nu g^{\alpha\beta}_{\;\;\downarrow},\qquad
g^{\alpha\beta}_{\;\;\downarrow} := \eta^{\alpha\rho}\eta^{\beta\sigma}g_{\rho\sigma}.
$$

$P$ では 1 階微分の積が消えるので $\partial_\mu\partial_\nu H^{\alpha\mu\beta\nu} = \eta^{\mu\nu}\partial_\mu\partial_\nu\mathfrak{g}^{\alpha\beta}+\eta^{\alpha\beta}\partial_\mu\partial_\nu\mathfrak{g}^{\mu\nu}-\eta^{\beta\mu}\partial_\mu\partial_\nu\mathfrak{g}^{\alpha\nu}-\eta^{\alpha\nu}\partial_\mu\partial_\nu\mathfrak{g}^{\beta\mu}$．これに上式を代入すると，4 項はそれぞれ $\tfrac12\eta^{\alpha\beta}\Box\gamma-\Box g^{\alpha\beta}_\downarrow$，$\tfrac12\eta^{\alpha\beta}\Box\gamma-\eta^{\alpha\beta}\partial_\mu\partial_\nu g^{\mu\nu}_\downarrow$，$-\tfrac12\partial^\alpha\partial^\beta\gamma+\partial^\beta\partial_\nu g^{\alpha\nu}_\downarrow$，$-\tfrac12\partial^\alpha\partial^\beta\gamma+\partial^\alpha\partial_\mu g^{\beta\mu}_\downarrow$ となり，足し合わせて

$$
\partial_\mu\partial_\nu H^{\alpha\mu\beta\nu}\big|_P
= -\Box g^{\alpha\beta}_{\downarrow} + \partial^\alpha\partial_\mu g^{\mu\beta}_{\downarrow} + \partial^\beta\partial_\mu g^{\mu\alpha}_{\downarrow} - \partial^\alpha\partial^\beta\gamma
+ \eta^{\alpha\beta}\left(\Box\gamma - \partial_\mu\partial_\nu g^{\mu\nu}_{\downarrow}\right).
$$

一方，局所慣性系での Ricci テンソル $R_{\alpha\beta} = \tfrac12(\partial^\mu\partial_\alpha g_{\mu\beta}+\partial^\mu\partial_\beta g_{\mu\alpha}-\Box g_{\alpha\beta}-\partial_\alpha\partial_\beta\gamma)$ と $R = \partial_\mu\partial_\nu g^{\mu\nu}_\downarrow - \Box\gamma$ から $2G^{\alpha\beta}=2R^{\alpha\beta}-\eta^{\alpha\beta}R$ を作ると上式と一致する．

したがって $\partial_\mu\partial_\nu H^{\alpha\mu\beta\nu}-2(-g)G^{\alpha\beta}$ は「局所慣性系で消える」量であり，2 階微分について線形な部分は両辺で相殺するので，1 階微分の 2 次形式になる．その明示形が (2.2) である（係数の決定は Landau–Lifshitz §96 の直接計算）．

**検証．** 本稿では (2.1)–(2.2) を，2 次多項式でランダムに与えた計量（係数は有理数）について，原点での値を厳密有理演算で計算し，全 16 成分で左辺 $-$ 右辺 $=0$ を確認した（[`ll_identity.py`](pn2_scripts/ll_identity.py)）．

### 2.2 調和ゲージと緩和方程式

調和ゲージ（de Donder ゲージ）

$$
\partial_\beta h^{\alpha\beta} = 0 \tag{2.3}
$$

を課す．$\Box_g x^\alpha = \frac{1}{\sqrt{-g}}\partial_\beta(\sqrt{-g}g^{\alpha\beta}) = \frac{1}{\sqrt{-g}}\partial_\beta\mathfrak{g}^{\alpha\beta}$ なので，これは座標 $x^\alpha$ が曲がった時空の調和関数であることと同値である．

(2.3) のもとで左辺 (2.1) を書き直す．$\partial_\mu\mathfrak{g}^{\mu\nu}=0$ を使うと

$$
\partial_\mu\partial_\nu(\mathfrak{g}^{\alpha\beta}\mathfrak{g}^{\mu\nu})
=\partial_\nu\!\left(\mathfrak{g}^{\mu\nu}\partial_\mu\mathfrak{g}^{\alpha\beta}\right)
=\mathfrak{g}^{\mu\nu}\partial_\mu\partial_\nu h^{\alpha\beta},
$$

$$
\partial_\mu\partial_\nu(\mathfrak{g}^{\alpha\nu}\mathfrak{g}^{\beta\mu})
=\partial_\mu\!\left(\mathfrak{g}^{\alpha\nu}\partial_\nu\mathfrak{g}^{\beta\mu}\right)
=\partial_\mu h^{\alpha\nu}\,\partial_\nu h^{\beta\mu}.
$$

ゆえに $\partial_\mu\partial_\nu H^{\alpha\mu\beta\nu} = \Box h^{\alpha\beta} + h^{\mu\nu}\partial_\mu\partial_\nu h^{\alpha\beta} - \partial_\mu h^{\alpha\nu}\partial_\nu h^{\beta\mu}$．これを (2.1) に入れ，Einstein 方程式 $2(-g)G^{\alpha\beta} = \frac{16\pi G}{c^4}(-g)T^{\alpha\beta}$ を使うと，**厳密な**緩和 Einstein 方程式

$$
\boxed{\;\Box h^{\alpha\beta} = \frac{16\pi G}{c^4}|g|\,T^{\alpha\beta} + \Lambda^{\alpha\beta}\;} \tag{2.4}
$$

を得る．ここで（(2.2) の最初の 2 項は (2.3) で消える）

$$
\begin{aligned}
\Lambda^{\alpha\beta} ={}& -h^{\mu\nu}\partial_\mu\partial_\nu h^{\alpha\beta} + \partial_\mu h^{\alpha\nu}\partial_\nu h^{\beta\mu}
+\tfrac12 g^{\alpha\beta}g_{\mu\nu}\partial_\lambda h^{\mu\tau}\partial_\tau h^{\nu\lambda}
-g^{\alpha\mu}g_{\nu\tau}\partial_\lambda h^{\beta\tau}\partial_\mu h^{\nu\lambda}
-g^{\beta\mu}g_{\nu\tau}\partial_\lambda h^{\alpha\tau}\partial_\mu h^{\nu\lambda}\\
&+g_{\mu\nu}g^{\lambda\tau}\partial_\lambda h^{\alpha\mu}\partial_\tau h^{\beta\nu}
+\tfrac18\left(2g^{\alpha\mu}g^{\beta\nu}-g^{\alpha\beta}g^{\mu\nu}\right)\left(2g_{\lambda\tau}g_{\epsilon\pi}-g_{\tau\epsilon}g_{\lambda\pi}\right)\partial_\mu h^{\lambda\pi}\partial_\nu h^{\tau\epsilon}.
\end{aligned}\tag{2.5}
$$

以下，(2.5) の 7 つの項を順に $\Lambda_{[1]},\dots,\Lambda_{[7]}$ と呼ぶ．

**整合性．** (2.4) の左辺は (2.3) により $\partial_\beta\Box h^{\alpha\beta}=0$．恒等式 $\partial_\beta\partial_\mu\partial_\nu H^{\alpha\mu\beta\nu}=0$（反対称性）と合わせると $\partial_\beta[|g|(T^{\alpha\beta}+t^{\alpha\beta}_\mathrm{LL})]=0$ となり，これは $\nabla_\beta T^{\alpha\beta}=0$ と同値である．すなわち (2.3)・(2.4) を解くことは，物質の運動方程式 $\nabla_\beta T^{\alpha\beta}=0$ と一体である（§4 で使う）．

---

## 3. 2PN 計量

### 3.1 物質変数とオーダー評価

$$
\sigma := \frac{T^{00}+T^{ii}}{c^2},\qquad \sigma_i := \frac{T^{0i}}{c},\qquad \sigma_{ij} := T^{ij}. \tag{3.1}
$$

非相対論的な束縛系では $\sigma\sim\rho$，$\sigma_i\sim\rho v$，$\sigma_{ij}\sim\rho v^2$ で，$v^2\sim GM/r$．(2.4) の右辺の物質項は $h^{00}\sim c^{-2}$，$h^{0i}\sim c^{-3}$，$h^{ij}\sim c^{-4}$ を与える．2PN 運動方程式には

$$
g_{00}\ \text{を}\ \mathcal{O}(c^{-6})\ \text{まで},\quad g_{0i}\ \text{を}\ \mathcal{O}(c^{-5})\ \text{まで},\quad g_{ij}\ \text{を}\ \mathcal{O}(c^{-4})\ \text{まで} \tag{3.2}
$$

が必要十分である（§4.2 のラグランジアン展開を見よ）．

### 3.2 ポテンシャルによる展開形

$g_{00}$ は 1 次で $g_{00}=-1-\tfrac12(h^{00}+h^{ii})+\dots$ のように組み合わせ $h^{00ii}:=h^{00}+h^{ii}$ にのみ依存するので，$h^{00}$ の代わりに $h^{00ii}$ を展開する．次の形を仮定する（Blanchet, Faye & Ponsot 1998 の形）：

$$
\begin{aligned}
h^{00}+h^{ii} &= -\frac{4V}{c^2} - \frac{8V^2}{c^4} + \frac{H_6}{c^6} + \mathcal{O}(c^{-8}),\qquad H_6 := -16\hat X - 8V\hat W - \frac{32}{3}V^3,\\
h^{0i} &= -\frac{4V_i}{c^3} - \frac{8}{c^5}\left(\hat R_i + VV_i\right) + \mathcal{O}(c^{-7}),\\
h^{ij} &= -\frac{4}{c^4}\left(\hat W_{ij}-\tfrac12\delta_{ij}\hat W\right) + \mathcal{O}(c^{-6}),\qquad \hat W := \hat W_{kk}.
\end{aligned}\tag{3.3}
$$

$V,V_i,\hat W_{ij},\hat R_i,\hat X$ が何を満たすべきかは §3.4 で (2.4) から決める．(3.3) から $h^{ii} = 2\hat W/c^4+\mathcal{O}(c^{-6})$，$h^{00} = -4V/c^2-(8V^2+2\hat W)/c^4+\mathcal{O}(c^{-6})$．

### 3.3 $h$ から $g_{\mu\nu}$ へ（逆変換の展開）

$k^\alpha{}_\beta := h^{\alpha\gamma}\eta_{\gamma\beta}$ とおくと $\det(\eta+h)=\det\eta\cdot\det(\delta+k)$ で，$\ln(-g) = \operatorname{tr}k - \tfrac12\operatorname{tr}k^2 + \tfrac13\operatorname{tr}k^3-\cdots$．(3.3) を入れると

$$
\operatorname{tr}k = -h^{00}+h^{ii} = \frac{4V}{c^2}+\frac{8V^2+4\hat W}{c^4}+\frac{A_6}{c^6},\quad
\operatorname{tr}k^2 = (h^{00})^2-2h^{0i}h^{0i}+h^{ij}h^{ij} = \frac{16V^2}{c^4}+\frac{64V^3+16V\hat W-32V_iV_i}{c^6},\quad
\operatorname{tr}k^3 = \frac{64V^3}{c^6}
$$

（$A_6 := -h^{00}_{(6)}+h^{ii}_{(6)}$，下付き $(n)$ は $c^{-n}$ の係数）．よって

$$
-g = 1+\frac{4V}{c^2}+\frac{8V^2+4\hat W}{c^4}+\mathcal{O}(c^{-6}),\qquad
\sqrt{-g} = 1+\frac{2V}{c^2}+\frac{2V^2+2\hat W}{c^4}+\frac{\tfrac12A_6-4V^3+8V_iV_i}{c^6}+\cdots \tag{3.4}
$$

（$\sqrt{-g}=\exp(\tfrac12\ln(-g))$ を $c^{-6}$ まで展開した）．次に $g_{\alpha\beta}=\sqrt{-g}\,\mathfrak{g}_{\alpha\beta}$，$\mathfrak{g}_{\alpha\beta}=(\eta+h)^{-1}_{\alpha\beta}=\eta-\eta h\eta+\eta h\eta h\eta-\cdots$ を成分ごとに展開する：

$$
(\eta+h)^{-1}_{00} = -1-h^{00}-(h^{00})^2+h^{0i}h^{0i}-(h^{00})^3+\cdots
= -1+\frac{4V}{c^2}+\frac{2\hat W-8V^2}{c^4}+\frac{-h^{00}_{(6)}-16V\hat W+16V_iV_i}{c^6},
$$

$$
(\eta+h)^{-1}_{0i} = h^{0i}+h^{00}h^{0i}+\cdots,\qquad (\eta+h)^{-1}_{ij} = \delta_{ij}-h^{ij}+\mathcal{O}(c^{-6}).
$$

これらを $\sqrt{-g}$ と掛けて整理すると，$c^{-6}$ の項では $-h^{00}_{(6)}-\tfrac12A_6 = -\tfrac12 H_6$ のように $h^{00ii}$ だけが残り，

$$
\boxed{
\begin{aligned}
g_{00} &= -1+\frac{2V}{c^2}-\frac{2V^2}{c^4}+\frac{8}{c^6}\left(\hat X+V_iV_i+\frac{V^3}{6}\right)+\mathcal{O}(c^{-8}),\\
g_{0i} &= -\frac{4V_i}{c^3}-\frac{8\hat R_i}{c^5}+\mathcal{O}(c^{-7}),\\
g_{ij} &= \delta_{ij}\left(1+\frac{2V}{c^2}+\frac{2V^2}{c^4}\right)+\frac{4\hat W_{ij}}{c^4}+\mathcal{O}(c^{-6}).
\end{aligned}} \tag{3.5}
$$

（$g_{00}$ の $c^{-6}$ 係数は途中で $-\tfrac12H_6-4V^3-4V\hat W+8V_iV_i$ となり，$H_6$ の定義を入れて上式になる．$g_{0i}$ の $c^{-5}$ では $-8\hat R_i-8VV_i+16VV_i-8VV_i=-8\hat R_i$．）

### 3.4 $\Lambda^{\alpha\beta}$ の展開と各ポテンシャルの方程式

(3.3) を (2.5) に代入し，$g^{\alpha\beta}=\mathfrak{g}^{\alpha\beta}/\sqrt{-g}$，$g_{\alpha\beta}$ は (3.4)・(3.5) の展開を使う．必要な次数は $\Lambda^{00}+\Lambda^{ii}$ が $c^{-6}$ まで，$\Lambda^{0i}$ が $c^{-5}$ まで，$\Lambda^{ij}$ が $c^{-4}$ まで．各次数に寄与するのは，2 次の項（$g\to\eta$）と，$c^{-6}$ に限り「$g$ の 1 次補正 × 2 次」の 3 次の項だけである．項ごとの寄与は次の通り（$\partial_i V$ 等は空間微分，$\partial_t V$ は時間微分）．

**$\Lambda^{ij}$，$c^{-4}$．** 寄与は $\Lambda_{[7]}$ のみ：

$$
\Lambda^{ij}_{(4)} = 4\,\partial_iV\partial_jV - 2\delta_{ij}\,\partial_kV\partial_kV. \tag{3.6}
$$

**$\Lambda^{0i}$，$c^{-5}$．** $\Lambda_{[5]}=16(\partial_tV\partial_iV+\partial_kV\partial_iV_k)$，$\Lambda_{[6]}=-16\,\partial_kV\partial_kV_i$，$\Lambda_{[7]}=-4\,\partial_tV\partial_iV$，他は 0．合計

$$
\Lambda^{0i}_{(5)} = 12\,\partial_tV\partial_iV + 16\,\partial_kV\left(\partial_iV_k-\partial_kV_i\right). \tag{3.7}
$$

**$\Lambda^{00}+\Lambda^{ii}$，$c^{-4}$．** $\Lambda_{[6]}$ のみ：$\Lambda^{00ii}_{(4)} = -16\,\partial_kV\partial_kV$．

**$\Lambda^{00}+\Lambda^{ii}$，$c^{-6}$．** 項ごとに

$$
\begin{aligned}
\Lambda_{[1]} &= -16V\partial_t^2V - 32V_i\partial_t\partial_iV + 8\hat W\Delta V - 16\hat W_{ij}\partial_{ij}V,\\
\Lambda_{[2]} &= 16\left[(\partial_tV)^2 + 2\partial_iV\partial_tV_i + \partial_iV_j\partial_jV_i\right],\qquad
\Lambda_{[3]} = -\Lambda_{[2]},\\
\Lambda_{[4]} = \Lambda_{[5]} &= 16\left[-(\partial_tV)^2+\partial_iV_j\partial_jV_i\right],\\
\Lambda_{[6]} &= 16\left[-4V\partial_kV\partial_kV+(\partial_tV)^2-\partial_kV\partial_k\hat W\right],\qquad
\Lambda_{[7]} = 8\left[V\partial_kV\partial_kV+(\partial_tV)^2\right],
\end{aligned}
$$

合計

$$
\Lambda^{00ii}_{(6)} = -16V\partial_t^2V - 8(\partial_tV)^2 - 56V\partial_kV\partial_kV - 32V_i\partial_t\partial_iV + 32\partial_iV_j\partial_jV_i - 16\partial_kV\partial_k\hat W + 8\hat W\Delta V - 16\hat W_{ij}\partial_{ij}V. \tag{3.8}
$$

（これらは [`lam_pieces.py`](pn2_scripts/lam_pieces.py) で (2.5) から機械的に再計算し確認した．）

(2.4) の物質項には (3.4) の $|g|$ を掛ける：$\frac{16\pi G}{c^4}|g|(T^{00}+T^{ii}) = \frac{16\pi G}{c^2}|g|\sigma$，$\frac{16\pi G}{c^4}|g|T^{0i} = \frac{16\pi G}{c^3}|g|\sigma_i$，$\frac{16\pi G}{c^4}|g|T^{ij}=\frac{16\pi G}{c^4}\sigma_{ij}+\cdots$．以下，次数ごとに (2.4) を解く．

**(a) $V$ と $V_i$．** $V,V_i$ を**厳密に**

$$
\Box V = -4\pi G\sigma,\qquad \Box V_i = -4\pi G\sigma_i \tag{3.9}
$$

の遅延解と定義する．すると $h^{00ii}$ の $c^{-2}$，$h^{0i}$ の $c^{-3}$ は (2.4) を満たす．

**(b) $h^{00ii}$ の $c^{-4}$．** $\Box(-8V^2/c^4) = -\frac{8}{c^4}\Delta(V^2)+\frac{8}{c^6}\partial_t^2(V^2)$ で，$\Delta(V^2)=2V\Delta V+2\partial_kV\partial_kV$，$\Delta V = -4\pi G\sigma + c^{-2}\partial_t^2V$（(3.9)）だから

$$
\Box\!\left(-\frac{8V^2}{c^4}\right) = \frac{64\pi GV\sigma-16\partial_kV\partial_kV}{c^4} + \frac{8\partial_t^2(V^2)-16V\partial_t^2V}{c^6}.
$$

$c^{-4}$ の右辺は $16\pi G\cdot 4V\sigma + \Lambda^{00ii}_{(4)} = 64\pi GV\sigma-16\partial_kV\partial_kV$ で一致する（これが $-8V^2$ という係数の理由）．$c^{-6}$ の余りは (d) に回す．

**(c) $h^{ij}$ の $c^{-4}$ と $\hat W_{ij}$．** (2.4) は $-4\Box(\hat W_{ij}-\tfrac12\delta_{ij}\hat W) = 16\pi G\sigma_{ij}+4\partial_iV\partial_jV-2\delta_{ij}\partial_kV\partial_kV$．トレースをとると $2\Box\hat W = 16\pi G\sigma_{kk}-2\partial_kV\partial_kV$，これを戻して

$$
\Box\hat W_{ij} = -4\pi G\left(\sigma_{ij}-\delta_{ij}\sigma_{kk}\right) - \partial_iV\partial_jV. \tag{3.10}
$$

**(d) $h^{00ii}$ の $c^{-6}$ と $\hat X$．** (b) の余りを含めて $c^{-6}$ の方程式は

$$
\Delta H_6 + 8\partial_t^2(V^2) - 16V\partial_t^2V = 16\pi G\left(8V^2+4\hat W\right)\sigma + \Lambda^{00ii}_{(6)}.
$$

$\Delta H_6 = -16\Delta\hat X - 8\Delta(V\hat W) - \frac{32}{3}\Delta(V^3)$ に，$\Delta(V\hat W) = \hat W\Delta V+V\Delta\hat W+2\partial_kV\partial_k\hat W$，$\Delta\hat W = 8\pi G\sigma_{kk}-\partial_kV\partial_kV$（(3.10) のトレース），$\Delta(V^3)=3V^2\Delta V+6V\partial_kV\partial_kV$，$\Delta V=-4\pi G\sigma$ を代入し，(3.8) と比べると，$V^2\sigma$，$\hat W\sigma$，$V(\partial V)^2$，$\partial V\cdot\partial\hat W$ の項はすべて相殺し，

$$
\Delta\hat X = -4\pi GV\sigma_{kk} + 2V_i\partial_t\partial_iV + V\partial_t^2V + \frac32(\partial_tV)^2 - 2\partial_iV_j\partial_jV_i + \hat W_{ij}\partial_{ij}V. \tag{3.11}
$$

（2PN では $\hat X$ は先頭次数のみ必要なので $\Box\to\Delta$．）

**(e) $h^{0i}$ の $c^{-5}$ と $\hat R_i$．** $-8\Box(\hat R_i+VV_i) = 16\pi G\cdot4V\sigma_i+\Lambda^{0i}_{(5)}$．$\Delta(VV_i)=V\Delta V_i+V_i\Delta V+2\partial_kV\partial_kV_i = -4\pi G(V\sigma_i+V_i\sigma)+2\partial_kV\partial_kV_i$ を移項し (3.7) を使うと

$$
\Delta\hat R_i = -4\pi G\left(V\sigma_i - V_i\sigma\right) - 2\partial_kV\partial_iV_k - \frac32\partial_tV\partial_iV. \tag{3.12}
$$

（$-2\partial_kV\partial_kV_i$ が (3.7) の $+2\partial_kV\partial_kV_i$ と相殺して，上の形になる．）

以上で (3.5) の計量が，(3.9)–(3.12) を解けば (2.4) を 2PN 精度で満たすことが示された．これは Blanchet, Faye & Ponsot, Phys. Rev. D 58, 124002 (1998)（arXiv:gr-qc/9804079）の式と一致する．

### 3.5 遅延積分の展開

(3.9) の遅延解を $|\boldsymbol{x}-\boldsymbol{x}'|/c$ について Taylor 展開する：

$$
V(\boldsymbol{x},t) = G\int\frac{\sigma(\boldsymbol{x}',t-|\boldsymbol{x}-\boldsymbol{x}'|/c)}{|\boldsymbol{x}-\boldsymbol{x}'|}d^3x'
= G\sum_{n\ge0}\frac{(-1)^n}{n!\,c^n}\partial_t^n\!\int\sigma(\boldsymbol{x}',t)\,|\boldsymbol{x}-\boldsymbol{x}'|^{n-1}d^3x'. \tag{3.13}
$$

奇数 $n$ の項は時間反転について奇で，放射反作用（2.5PN 以上）を与える．実際，$n=1$ は $-\frac{G}{c}\frac{d}{dt}\int\sigma$ で空間的に一様（$\partial_iV$ に寄与しない），$n=3$ は $|\boldsymbol{x}-\boldsymbol{x}'|^2 = x^2-2\boldsymbol{x}\cdot\boldsymbol{x}'+x'^2$ と分けると $\frac{d^3}{dt^3}\int\sigma\boldsymbol{x}'=\mathcal{O}(c^{-2})$（Newton 近似で重心の加速度が 0）などにより，$g_{00}$ への寄与は $\mathcal{O}(c^{-7})$ の勾配しか与えない．したがって 2PN までは偶数項（時間対称部分）のみを残す：

$$
V = G\!\int\!\frac{\sigma}{r'}\,d^3x' + \frac{G}{2c^2}\partial_t^2\!\int\!\sigma\,r'\,d^3x' + \frac{G}{24c^4}\partial_t^4\!\int\!\sigma\,r'^3\,d^3x'+\cdots,\qquad r':=|\boldsymbol{x}-\boldsymbol{x}'|, \tag{3.14}
$$

$V_i$ も同様（$c^{-2}$ まで）．$\hat W_{ij},\hat R_i,\hat X$ は先頭次数のみ必要なので Poisson 積分 $\Delta^{-1}$ で解く．

---

## 4. ポテンシャルで書いた運動方程式（任意の $N$）

### 4.1 点粒子と測地線

質点の作用 $S_a = -m_ac\int ds$ から，粒子 $a$ のラグランジアンは

$$
L_a = -m_ac^2\sqrt{Q},\qquad Q := -g_{\mu\nu}(t,\boldsymbol{y}_a)\frac{v^\mu v^\nu}{c^2},\quad v^\mu=(c,\boldsymbol{v}_a). \tag{4.1}
$$

$\nabla_\mu T^{\mu\nu}=0$（§2.2 の整合性条件）は点粒子に対して測地線方程式と同値で，その Euler–Lagrange 形が $\frac{d}{dt}\frac{\partial L_a}{\partial v^i}=\frac{\partial L_a}{\partial y^i}$ である．ただし計量は粒子 $a$ の位置で発散するので，§5.2 の Hadamard 正則化した値 $(\cdot)_a$ を代入する．

### 4.2 ラグランジアンの展開

(3.5) を (4.1) に代入して $c^{-1}$ で展開すると（$v:=|\boldsymbol{v}_a|$，ポテンシャルは $(\cdot)_a$）

$$
\begin{aligned}
\frac{L_a}{m_a} = -c^2 &+ \frac{v^2}{2}+V
+\frac{1}{c^2}\left(\frac{v^4}{8}+\frac32Vv^2-\frac12V^2-4V_iv^i\right)\\
&+\frac{1}{c^4}\left(\frac{v^6}{16}+\frac78Vv^4+\frac94V^2v^2+\frac{V^3}{6}-2(V_iv^i)v^2-4VV_iv^i+4V_iV_i+2\hat W_{ij}v^iv^j+4\hat X-8\hat R_iv^i\right)+\mathcal{O}(c^{-6}).
\end{aligned}\tag{4.2}
$$

$\hat X$，$\hat R_i$，$\hat W_{ij}$ が $c^{-4}$ に，$V_i$ が $c^{-2}$ に入ることから，(3.2) の次数が必要十分であることがわかる．

運動量 $P_i := \partial L_a/(m_a\partial v^i)$ と力 $F_i:=\partial L_a/(m_a\partial y^i)$ は

$$
\begin{aligned}
P_i ={}& v_i + \frac{1}{c^2}\left(\frac12v^2v_i+3Vv_i-4V_i\right)\\
&+\frac{1}{c^4}\left(\frac38v^4v_i+\frac72Vv^2v_i+\frac92V^2v_i-2v^2V_i-4(V_jv_j)v_i-4VV_i+4\hat W_{ij}v_j-8\hat R_i\right),\\
F_i ={}& \partial_iV + \frac{1}{c^2}\left(\frac32v^2\partial_iV-V\partial_iV-4v_j\partial_iV_j\right)\\
&+\frac{1}{c^4}\Big(\frac78v^4\partial_iV+\frac92Vv^2\partial_iV+\frac12V^2\partial_iV-2v^2v_j\partial_iV_j-4(V_jv_j)\partial_iV-4Vv_j\partial_iV_j\\
&\qquad\quad+8V_j\partial_iV_j+2v_jv_k\partial_i\hat W_{jk}+4\partial_i\hat X-8v_j\partial_i\hat R_j\Big),
\end{aligned}\tag{4.3}
$$

運動方程式は

$$
\frac{dP_i}{dt} = F_i. \tag{4.4}
$$

ここで $\frac{d}{dt}(U)_a$ は世界線に沿った微分で，Hadamard 正則化と可換に $\frac{d}{dt}(U)_a = \big((\partial_t+v_a^k\partial_k)U\big)_a$ と計算できる（$(\partial_t+\boldsymbol{v}_a\cdot\nabla)$ は $\boldsymbol{x}-\boldsymbol{y}_a$ を固定した時間微分であり，$r_a$ の冪展開の構造を保つため）．

### 4.3 1PN までの一般式

(4.3)・(4.4) を $c^{-2}$ まで解く．$dP_i/dt$ の $c^{-2}$ 項では $\boldsymbol{a}=\nabla V+\mathcal{O}(c^{-2})$ を代入してよいので

$$
a_i = \partial_iV + \frac{1}{c^2}\Big[v^2\partial_iV - 4V\partial_iV - 4v_j\partial_iV_j - (v_j\partial_jV)v_i - 3\frac{dV}{dt}v_i + 4\frac{dV_i}{dt}\Big] + \mathcal{O}(c^{-4}), \tag{4.5}
$$

ただし $\partial_iV$（先頭の項）は $V$ の 1PN 補正を含めて評価する．$c^{-2}$ の括弧内は Newton 近似のポテンシャルでよい．
（導出：$\frac{dP_i}{dt}=a_i+c^{-2}[(v\cdot a)v_i+\tfrac12v^2a_i+3\dot Vv_i+3Va_i-4\dot V_i]$ を移項し，$\tfrac32v^2\partial_iV-\tfrac12v^2a_i\to v^2\partial_iV$，$-V\partial_iV-3Va_i\to-4V\partial_iV$．）

---

## 5. 点質量：ソース，正則化，基本的な Poisson 積分

### 5.1 エネルギー運動量テンソルと実効質量

点質量の作用 $-\sum_a m_ac\int ds_a$ を $g_{\mu\nu}$ で変分すると

$$
T^{\mu\nu}(\boldsymbol{x},t) = \sum_a \mu_a\,v_a^\mu v_a^\nu\,\delta^3(\boldsymbol{x}-\boldsymbol{y}_a(t)),\qquad
\mu_a := \frac{m_a}{\left(\sqrt{-g}\,\sqrt{Q}\right)_a},\quad v_a^\mu = (c,\boldsymbol{v}_a). \tag{5.1}
$$

（$\int d\tau\,\delta(ct-y^0(\tau)) = c^{-1}\,d\tau/dt$，$dt/d\tau = 1/\sqrt{Q}$ を使った．）よって (3.1) は

$$
\sigma = \sum_a\tilde\mu_a\delta_a,\quad \tilde\mu_a := \mu_a\left(1+\frac{v_a^2}{c^2}\right),\qquad
\sigma_i = \sum_a\mu_av_a^i\delta_a,\qquad \sigma_{ij} = \sum_a\mu_av_a^iv_a^j\delta_a, \tag{5.2}
$$

$\delta_a := \delta^3(\boldsymbol{x}-\boldsymbol{y}_a)$．(3.4) から $1/\sqrt{-g} = 1-\frac{2V}{c^2}+\frac{2V^2-2\hat W}{c^4}$，(4.2) から $\sqrt{Q} = 1-A$，$A=\frac{\frac12v^2+V}{c^2}+\frac{\frac18v^4+\frac32Vv^2-\frac12V^2-4V_iv^i}{c^4}$，$1/\sqrt Q = 1+A+A^2 = 1+\frac{\frac12v^2+V}{c^2}+\frac{\frac38v^4+\frac52Vv^2+\frac12V^2-4V_iv^i}{c^4}$．これらを掛けて

$$
\tilde\mu_a = m_a\left\{1+\frac{1}{c^2}\Big[\frac32v_a^2-(V)_a\Big]+\frac{1}{c^4}\Big[\frac78v_a^4+\frac12(V)_av_a^2+\frac12(V)_a^2-4(V_i)_av_a^i-2(\hat W_{kk})_a\Big]\right\},\qquad
\mu_a = m_a\left\{1+\frac{1}{c^2}\Big[\frac12v_a^2-(V)_a\Big]+\cdots\right\}. \tag{5.3}
$$

$c^{-2}$ の項の $(V)_a$ は 1PN 精度で評価する（$c^{-4}$ に寄与する）．

### 5.2 Hadamard 正則化

場 $F(\boldsymbol{x})$ が粒子 1 の近傍で $F = \sum_{p\ge p_0} r_1^p f_p(\boldsymbol{n}_1)$ と展開されるとき，

$$
(F)_1 := \int\frac{d\Omega_1}{4\pi}\,f_0(\boldsymbol{n}_1) \tag{5.4}
$$

を正則化値とする（Hadamard partie finie．Blanchet & Faye, J. Math. Phys. 41, 7675 (2000), arXiv:gr-qc/0004008）．$F\delta_1 := (F)_1\delta_1$ と定める．発散積分は

$$
\mathrm{Pf}\!\int d^3x\,F := \text{FP}_{\epsilon\to0}\int_{r_1>\epsilon,\ r_2>\epsilon}d^3x\,F \tag{5.5}
$$

（$\epsilon$ の負冪を捨てる．$\ln\epsilon$ 項が出る場合は尺度 $s$ が必要だが，本稿の 2PN 計算では一度も現れなかった．）

主な帰結：(i) 自己場 $f(\boldsymbol{n}_1)r_1^{-k}$（$k\ge1$）の値と勾配は 0．(ii) $\boldsymbol{x}-\boldsymbol{y}_1$ だけの関数 $F$ について $\big((\partial_t+\boldsymbol{v}_1\cdot\nabla)F\big)_1 = 0$ が厳密に成り立つ．(iii) Poisson 積分 $P=\Delta^{-1}S := -\frac{1}{4\pi}\mathrm{Pf}\!\int\frac{S(\boldsymbol{x}')}{|\boldsymbol{x}-\boldsymbol{x}'|}d^3x'$ について，対数項がない限り

$$
(\partial_kP)_1 = -\frac{1}{4\pi}\,\mathrm{Pf}\!\int d^3x\;S(\boldsymbol{x})\,\frac{n_1^k}{r_1^2}. \tag{5.6}
$$

（§7.3 で使う．初等関数表示が分かっている $P$ について (5.6) の両辺を独立に計算し一致を確認した：[`check_sol.py`](pn2_scripts/check_sol.py)．）

### 5.3 基本的な Poisson 積分

(a) $\Delta r_a^{-1} = -4\pi\delta_a$，$\Delta r_a = 2r_a^{-1}$，$\Delta r_a^3 = 12r_a$．

(b) **Fock 関数**．$S:=r_1+r_2+r_{12}$，$g:=\ln S$ とおくと

$$
\Delta g = \frac{1}{r_1r_2}. \tag{5.7}
$$

証明：$\partial_ig = (n_1^i+n_2^i)/S$，$\partial_in_a^i = 2/r_a$ より $\Delta g = \frac{2(r_1+r_2)}{r_1r_2S}-\frac{2+2\boldsymbol{n}_1\cdot\boldsymbol{n}_2}{S^2}$．余弦定理 $\boldsymbol{n}_1\cdot\boldsymbol{n}_2 = \frac{r_1^2+r_2^2-r_{12}^2}{2r_1r_2}$ から $2+2\boldsymbol{n}_1\cdot\boldsymbol{n}_2 = \frac{(r_1+r_2)^2-r_{12}^2}{r_1r_2} = \frac{S(r_1+r_2-r_{12})}{r_1r_2}$．よって $\Delta g = \frac{2(r_1+r_2)-(r_1+r_2-r_{12})}{r_1r_2S} = \frac{1}{r_1r_2}$．∎

$\partial_{1i}:=\partial/\partial y_1^i$ などと書く．$\Delta$ と $\partial_{a}$ は可換で，$\partial_i r_a^{-1} = -\partial_{ai}r_a^{-1}$ なので，$a\neq b$ に対して

$$
\Delta^{-1}\!\left[\partial_ir_a^{-1}\,\partial_jr_b^{-1}\right] = \partial_{ai}\partial_{bj}g,\qquad
\Delta^{-1}\!\left[r_a^{-1}\,\partial_{ij}r_b^{-1}\right] = \partial_{bi}\partial_{bj}g,\qquad
\Delta^{-1}\!\left[r_a^{-1}\,\partial_ir_b^{-1}\right] = -\partial_{bi}g. \tag{5.8}
$$

右辺は無限遠で減衰するので Poisson 積分そのものである（$\partial_{ij}r_b^{-1}$ の超関数部分 $-\frac{4\pi}{3}\delta_{ij}\delta_b$ も自動的に含まれる）．具体形は

$$
\partial_{1i}g = \frac{n_{12}^i-n_1^i}{S},\quad
\partial_{2i}g = -\frac{n_{12}^i+n_2^i}{S},\quad
\partial_{1i}\partial_{2j}g = -\frac{\delta_{ij}-n_{12}^in_{12}^j}{r_{12}S}+\frac{(n_{12}^i-n_1^i)(n_2^j+n_{12}^j)}{S^2},
$$

$$
\partial_{2i}\partial_{2j}g = \frac{1}{S}\left[\frac{\delta_{ij}-n_2^in_2^j}{r_2}+\frac{\delta_{ij}-n_{12}^in_{12}^j}{r_{12}}\right]-\frac{(n_2^i+n_{12}^i)(n_2^j+n_{12}^j)}{S^2}. \tag{5.9}
$$

（$\partial_{1k}r_1=-n_1^k$，$\partial_{1k}r_{12}=n_{12}^k$，$\partial_{1k}n_1^j=-(\delta_{jk}-n_1^jn_1^k)/r_1$，$\partial_{2k}n_{12}^j = -(\delta_{jk}-n_{12}^jn_{12}^k)/r_{12}$ などから．）

(c) **自己項**（$a=b$，Hadamard の意味で）．$\Delta(n^in^jr^{-2}) = (2\delta_{ij}-4n^in^j)r^{-4}$，$\Delta(r^{-2}) = 2r^{-4}$（超関数としても $\delta$ 項なし）から

$$
\Delta^{-1}\!\left[\partial_ir^{-1}\partial_jr^{-1}\right] = \frac{\delta_{ij}-n^in^j}{4r^2},\qquad
\Delta^{-1}\!\left[r^{-1}\partial_{ij}r^{-1}\right] = \frac{\delta_{ij}-3n^in^j}{4r^2},\qquad
\Delta^{-1}\!\left[r^{-1}\partial_ir^{-1}\right] = \frac{n^i}{2r}. \tag{5.10}
$$

（2 番目は $r^{-1}\partial_{ij}r^{-1}=(3n^in^j-\delta_{ij})r^{-4}$ と Hadamard 規則 $r^{-1}\delta=0$ から，3 番目は $r^{-1}\partial_ir^{-1}=\frac12\partial_i r^{-2}$ と $\Delta\ln r = r^{-2}$ から．）

以下，$D_{ij}(a,b):=\Delta^{-1}[\partial_ir_a^{-1}\partial_jr_b^{-1}]$，$E_{ij}(a,b):=\Delta^{-1}[r_a^{-1}\partial_{ij}r_b^{-1}]$，$F_i(a,b):=\Delta^{-1}[r_a^{-1}\partial_ir_b^{-1}]$ と書く．

---

## 6. $N$ 体 1PN：EIH 方程式（式 (4) の再現）

1PN には $V$ を $c^{-2}$ まで，$V_i$ を先頭次数まで知ればよい．(3.14)・(5.2)・(5.3) より

$$
V = \sum_b\frac{G\tilde\mu_b}{r_b}+\frac{G}{2c^2}\sum_b\partial_t^2(m_br_b),\qquad V_i = \sum_b\frac{Gm_bv_b^i}{r_b}. \tag{6.1}
$$

$\partial_t r_b = -\boldsymbol{n}_b\cdot\boldsymbol{v}_b$，$\partial_t^2 r_b = \frac{v_b^2-(\boldsymbol{n}_b\cdot\boldsymbol{v}_b)^2}{r_b}-\boldsymbol{n}_b\cdot\boldsymbol{a}_b$，
$\partial_i\partial_t^2r_b = \frac{-n_b^iv_b^2-2(n_bv_b)v_b^i+3(n_bv_b)^2n_b^i}{r_b^2}-\frac{a_b^i-n_b^i(n_ba_b)}{r_b}$．
粒子 $a$ で正則化すると（$b=a$ の自己項は §5.2(i) で 0，$\boldsymbol{n}_b\to\boldsymbol{n}_{ab}$）

$$
\begin{aligned}
(\partial_iV)_a ={}& -\sum_{b\neq a}\frac{Gm_bn_{ab}^i}{r_{ab}^2}\left[1+\frac{1}{c^2}\Big(\frac32v_b^2-\sum_{c\neq b}\frac{Gm_c}{r_{bc}}\Big)\right]\\
&+\frac{1}{2c^2}\sum_{b\neq a}Gm_b\left[\frac{-n_{ab}^iv_b^2-2(n_{ab}v_b)v_b^i+3(n_{ab}v_b)^2n_{ab}^i}{r_{ab}^2}-\frac{a_b^i-n_{ab}^i(n_{ab}a_b)}{r_{ab}}\right],\\
(V)_a &= \sum_{c\neq a}\frac{Gm_c}{r_{ac}},\quad
v_a^j(\partial_iV_j)_a = -\sum_{b\neq a}\frac{Gm_b(v_av_b)n_{ab}^i}{r_{ab}^2},\quad
\Big(\frac{dV}{dt}\Big)_a = -\sum_{b\neq a}\frac{Gm_b\,\boldsymbol{n}_{ab}\cdot(\boldsymbol{v}_a-\boldsymbol{v}_b)}{r_{ab}^2},\\
\Big(\frac{dV_i}{dt}\Big)_a &= \sum_{b\neq a}Gm_b\left[\frac{a_b^i}{r_{ab}}-\frac{v_b^i\,\boldsymbol{n}_{ab}\cdot(\boldsymbol{v}_a-\boldsymbol{v}_b)}{r_{ab}^2}\right].
\end{aligned}\tag{6.2}
$$

これらを (4.5) に代入して $\frac{Gm_b}{r_{ab}^2}\boldsymbol{n}_{ab}$，$\boldsymbol{v}_a-\boldsymbol{v}_b$，$\boldsymbol{a}_b$ ごとに整理する：

- $\boldsymbol{n}_{ab}$ 方向：(6.2) 1 行目から $-\frac32v_b^2+\sum_{c\neq b}\frac{Gm_c}{r_{bc}}-\frac12v_b^2+\frac32(n_{ab}v_b)^2+\frac{r_{ab}}{2}(n_{ab}a_b)$，$v^2\partial_iV$ から $-v_a^2$，$-4V\partial_iV$ から $+4\sum_{c\neq a}\frac{Gm_c}{r_{ac}}$，$-4v_j\partial_iV_j$ から $+4(v_av_b)$．
- 速度方向：$-(v\cdot\partial V)v_a$ から $(n_{ab}v_a)\boldsymbol{v}_a$，$-3\dot V\boldsymbol{v}_a$ から $3\,\boldsymbol{n}_{ab}\cdot(\boldsymbol{v}_a-\boldsymbol{v}_b)\,\boldsymbol{v}_a$，(6.2) と $4\dot V_i$ から $\big[-(n_{ab}v_b)-4\,\boldsymbol{n}_{ab}\cdot(\boldsymbol{v}_a-\boldsymbol{v}_b)\big]\boldsymbol{v}_b$．合計 $\big[4(n_{ab}v_a)-3(n_{ab}v_b)\big](\boldsymbol{v}_a-\boldsymbol{v}_b)$．
- 加速度：$-\frac{Gm_b}{2r_{ab}}\boldsymbol{a}_b+\frac{4Gm_b}{r_{ab}}\boldsymbol{a}_b = \frac72\frac{Gm_b}{r_{ab}}\boldsymbol{a}_b$．

結果は EIH 方程式

$$
\boxed{
\begin{aligned}
\boldsymbol{a}_a ={}& -\sum_{b\neq a}\frac{Gm_b}{r_{ab}^2}\boldsymbol{n}_{ab}
+\frac{1}{c^2}\sum_{b\neq a}\frac{Gm_b}{r_{ab}^2}\boldsymbol{n}_{ab}\Big[-v_a^2-2v_b^2+4(v_av_b)+\frac32(n_{ab}v_b)^2\\
&\qquad+4\sum_{c\neq a}\frac{Gm_c}{r_{ac}}+\sum_{c\neq b}\frac{Gm_c}{r_{bc}}+\frac{r_{ab}}{2}(\boldsymbol{n}_{ab}\cdot\boldsymbol{a}_b)\Big]\\
&+\frac{1}{c^2}\sum_{b\neq a}\frac{Gm_b}{r_{ab}^2}\big[4(n_{ab}v_a)-3(n_{ab}v_b)\big](\boldsymbol{v}_a-\boldsymbol{v}_b)
+\frac{7}{2c^2}\sum_{b\neq a}\frac{Gm_b}{r_{ab}}\boldsymbol{a}_b,
\end{aligned}} \tag{6.3}
$$

$\boldsymbol{a}_b = -\sum_{c\neq b}Gm_c\boldsymbol{n}_{bc}/r_{bc}^2$（Newton）を代入する．$c=a$ の項を和から分離すると，$\sum_{c\neq b}\frac{Gm_c}{r_{bc}}\ni\frac{Gm_a}{r_{ab}}$，$\frac{r_{ab}}{2}(n_{ab}a_b)\ni\frac{Gm_a}{2r_{ab}}$，$\frac72\frac{Gm_b}{r_{ab}}\boldsymbol{a}_b\ni\frac72\frac{Gm_a}{r_{ab}}\cdot\frac{Gm_b}{r_{ab}^2}\boldsymbol{n}_{ab}$ の和が $5Gm_a/r_{ab}$ となり，Portegies Zwart et al. (2022) の式 (4)（$\boldsymbol{r}_{ij}=\boldsymbol{r}_i-\boldsymbol{r}_j$）と項ごとに一致する．
数値確認：$N=4$，ランダムな質量・位置・速度で (4.5)+(6.2) と式 (4) の差は $\max|\Delta a|\approx 3\times10^{-16}$（1PN 補正の大きさ $\sim0.6$）．[`eih_check.py`](pn2_scripts/eih_check.py)

---

## 7. 2 体 2PN

以下 $N=2$．$\boldsymbol{a}_a,\dot{\boldsymbol a}_a,\ddot{\boldsymbol a}_a$ は最後にまとめてオーダー縮約する（§7.4）．

### 7.1 場としてのポテンシャル

$$
\begin{aligned}
V ={}& \frac{G\tilde\mu_1}{r_1}+\frac{G\tilde\mu_2}{r_2}+\frac{G}{2c^2}\partial_t^2\!\left(\tilde\mu_1r_1+\tilde\mu_2r_2\right)+\frac{G}{24c^4}\partial_t^4\!\left(m_1r_1^3+m_2r_2^3\right),\\
V_i ={}& \frac{G\mu_1v_1^i}{r_1}+\frac{G\mu_2v_2^i}{r_2}+\frac{G}{2c^2}\partial_t^2\!\left(m_1v_1^ir_1+m_2v_2^ir_2\right),\\
\hat W_{ij} ={}& \sum_a\frac{Gm_a(v_a^iv_a^j-\delta_{ij}v_a^2)}{r_a}-G^2\Big[m_1^2\frac{\delta_{ij}-n_1^in_1^j}{4r_1^2}+m_2^2\frac{\delta_{ij}-n_2^in_2^j}{4r_2^2}+m_1m_2\left(\partial_{1i}\partial_{2j}g+\partial_{1j}\partial_{2i}g\right)\Big],\\
\hat R_i ={}& \sum_a\frac{Gm_a\left[(V)_av_a^i-(V_i)_a\right]}{r_a}+G^2\sum_{a,b}m_am_b\left(-2v_b^k+\tfrac32v_a^k\right)D_{ki}(a,b),
\end{aligned}\tag{7.1}
$$

（$\hat W_{ij}$ は (3.10) の右辺を (5.8)・(5.10) で積分．$\hat R_i$ は (3.12) で $-2\partial_kV\partial_iV_k = -2\sum_{a,b}G^2m_am_bv_b^k\partial_kr_a^{-1}\partial_ir_b^{-1}$，$-\frac32\partial_tV\partial_iV = +\frac32\sum G^2m_am_bv_a^k\partial_kr_a^{-1}\partial_ir_b^{-1}$．）
$\hat X$ は勾配 $(\partial_i\hat X)_1$ のみ必要で，(3.11) の各項を点質量で書くと

$$
\begin{aligned}
\Delta\hat X ={}& \underbrace{-4\pi G\sum_am_av_a^2(V)_a\delta_a}_{X_1}
\underbrace{-2\sum_{a,b}G^2m_am_bv_a^iv_b^j\,r_a^{-1}\partial_{ij}r_b^{-1}}_{X_2}
+\underbrace{\sum_{a,b}G^2m_am_b\,r_a^{-1}\left(v_b^iv_b^j\partial_{ij}r_b^{-1}-a_b^i\partial_ir_b^{-1}\right)}_{X_3}\\
&+\underbrace{\tfrac32\sum_{a,b}G^2m_am_bv_a^iv_b^j\,\partial_ir_a^{-1}\partial_jr_b^{-1}}_{X_4}
\underbrace{-2\sum_{a,b}G^2m_am_bv_a^jv_b^i\,\partial_ir_a^{-1}\partial_jr_b^{-1}}_{X_5}
+\underbrace{\hat W^\mathrm{C}_{ij}\partial_{ij}V}_{X_{6}^\mathrm{C}}+\underbrace{\hat W^\mathrm{NC}_{ij}\partial_{ij}V}_{X_6^\mathrm{NC}},
\end{aligned}\tag{7.2}
$$

$\hat W^\mathrm{C}$，$\hat W^\mathrm{NC}$ は (7.1) の第 1 項（コンパクト），第 2 項（非コンパクト，$G^2$）．$X_1$–$X_6^\mathrm{C}$ は (5.8)・(5.10) で初等関数表示に積分できる（$X_1\to\sum_aGm_av_a^2(V)_a/r_a$，$X_2,X_3,X_6^\mathrm{C}\to E,F$，$X_4,X_5\to D$）．

粒子 2 での値（(5.3) の $\tilde\mu_2$ に必要．粒子 1 の値の $1\leftrightarrow2$，$\boldsymbol{n}_{12}\to-\boldsymbol{n}_{12}$）：

$$
(V)_2 = \frac{Gm_1}{r_{12}}+\frac{Gm_1}{c^2}\left[\frac{2v_1^2}{r_{12}}-\frac{(n_{12}v_1)^2}{2r_{12}}-\frac{Gm_2}{r_{12}^2}+\frac{(n_{12}a_1)}{2}\right],\quad
(V_i)_2 = \frac{Gm_1v_1^i}{r_{12}},\quad
(\hat W_{kk})_2 = -\frac{2Gm_1v_1^2}{r_{12}}-\frac{G^2(m_1^2-2m_1m_2)}{2r_{12}^2}.
$$

（$(\hat W^\mathrm{NC}_{kk})_2$ は $(\partial_{1k}\partial_{2k}g)_2 = -\frac{1}{2r_{12}^2}$ と自己項 $\frac{m_1^2}{2r_{12}^2}$ から．$\hat W^\mathrm{NC}_{kk} = -\frac{V^2}{2}+\Delta^{-1}(V\Delta V)$ からも同じ値が出る．）
これを (5.3) に入れると

$$
\tilde\mu_2 = m_2\Big\{1+\frac{1}{c^2}\Big[\frac32v_2^2-\frac{Gm_1}{r_{12}}\Big]
+\frac{1}{c^4}\Big[\frac78v_2^4+\frac{Gm_1}{r_{12}}\Big(2v_1^2-4(v_1v_2)+\frac12v_2^2+\frac12(n_{12}v_1)^2\Big)-\frac{Gm_1}{2}(n_{12}a_1)+\frac{3G^2m_1^2}{2r_{12}^2}-\frac{G^2m_1m_2}{r_{12}^2}\Big]\Big\}.
$$

### 7.2 粒子 1 での正則化値

(5.4) に従い，$\boldsymbol{x}=\boldsymbol{y}_1+r_1\boldsymbol{n}_1$ として $r_1$ の Laurent 展開の $r_1^0$ 係数を $\boldsymbol{n}_1$ について角度平均する（$r_2 = \sqrt{r_{12}^2+2r_{12}r_1(n_1n_{12})+r_1^2}$，$\boldsymbol{n}_2=(r_1\boldsymbol{n}_1+r_{12}\boldsymbol{n}_{12})/r_2$ を展開）．時間微分は §4.2 のとおり $\frac{d}{dt}(U)_1 = ((\partial_t+\boldsymbol{v}_1\cdot\nabla)U)_1$．加速度とその時間微分は未縮約のまま示す．

$$
(V)_1 = \frac{Gm_2}{r_{12}}+\frac{1}{c^2}\left[\frac{2Gm_2v_2^2}{r_{12}}-\frac{Gm_2(n_{12}v_2)^2}{2r_{12}}-\frac{G^2m_1m_2}{r_{12}^2}-\frac{Gm_2}{2}(n_{12}a_2)\right],
$$

$$
\begin{aligned}
\Big(\frac{dV}{dt}\Big)_1 ={}& \frac{Gm_2}{r_{12}^2}\big[(n_{12}v_2)-(n_{12}v_1)\big]
+\frac{Gm_2}{c^2}\Big[\frac{2Gm_1}{r_{12}^3}\big((n_{12}v_1)-(n_{12}v_2)\big)
+\frac{(n_{12}v_2)}{r_{12}^2}\Big(3v_2^2-(v_1v_2)-\tfrac32(n_{12}v_2)^2+\tfrac32(n_{12}v_1)(n_{12}v_2)\Big)\\
&-\frac{2(n_{12}v_1)v_2^2}{r_{12}^2}+\frac{(n_{12}a_2)}{2r_{12}}\big((n_{12}v_1)-3(n_{12}v_2)\big)-\frac{(v_1a_2)}{2r_{12}}+\frac{9(v_2a_2)}{2r_{12}}-\frac12(n_{12}\dot a_2)\Big],
\end{aligned}
$$


$$
(\partial_iV)_1 = \Big[- \frac{G m_{2}}{r_{12}^{2}}\Big]n_{12}^i
+\frac{1}{c^{2}}\Big\{\Big[\frac{G^{2} m_{1} m_{2}}{r_{12}^{3}} + \frac{G {(n_{12}a_2)} m_{2}}{2 r_{12}} + \frac{3 G {(n_{12}v_2)}^{2} m_{2}}{2 r_{12}^{2}} - \frac{2 G {v_2^2} m_{2}}{r_{12}^{2}}\Big]n_{12}^i + \Big[- \frac{G {(n_{12}v_2)} m_{2}}{r_{12}^{2}}\Big]v_2^i + \Big[- \frac{G m_{2}}{2 r_{12}}\Big]a_2^i\Big\}
+\frac{1}{c^{4}}\Big\{\Big[- \frac{3 G^{3} m_{1}^{2} m_{2}}{2 r_{12}^{4}} + \frac{G^{3} m_{1} m_{2}^{2}}{r_{12}^{4}} + \frac{G^{2} {(n_{12}a_1)} m_{1} m_{2}}{r_{12}^{2}} - \frac{G^{2} {(n_{12}a_2)} m_{1} m_{2}}{r_{12}^{2}} - \frac{2 G^{2} {(n_{12}v_1)}^{2} m_{1} m_{2}}{r_{12}^{3}} + \frac{4 G^{2} {(n_{12}v_1)} {(n_{12}v_2)} m_{1} m_{2}}{r_{12}^{3}} - \frac{4 G^{2} {(n_{12}v_2)}^{2} m_{1} m_{2}}{r_{12}^{3}} - \frac{3 G^{2} {v_1^2} m_{1} m_{2}}{2 r_{12}^{3}} + \frac{G^{2} {v_2^2} m_{1} m_{2}}{2 r_{12}^{3}} + \frac{3 G^{2} {(v_1v_2)} m_{1} m_{2}}{r_{12}^{3}} - \frac{G r_{12} {(n_{12}\ddot a_2)} m_{2}}{8} - \frac{G {(n_{12}v_2)} {(n_{12}\dot a_2)} m_{2}}{2} - \frac{3 G {(n_{12}a_2)}^{2} m_{2}}{8} + 2 G {(v_2\dot a_2)} m_{2} + \frac{15 G {a_2^2} m_{2}}{8} - \frac{9 G {(n_{12}v_2)}^{2} {(n_{12}a_2)} m_{2}}{4 r_{12}} + \frac{9 G {(n_{12}v_2)} {(v_2a_2)} m_{2}}{2 r_{12}} + \frac{3 G {v_2^2} {(n_{12}a_2)} m_{2}}{2 r_{12}} - \frac{15 G {(n_{12}v_2)}^{4} m_{2}}{8 r_{12}^{2}} + \frac{9 G {(n_{12}v_2)}^{2} {v_2^2} m_{2}}{2 r_{12}^{2}} - \frac{2 G v_2^4 m_{2}}{r_{12}^{2}}\Big]n_{12}^i + \Big[- \frac{G^{2} {(n_{12}v_1)} m_{1} m_{2}}{r_{12}^{3}} + \frac{2 G^{2} {(n_{12}v_2)} m_{1} m_{2}}{r_{12}^{3}} + \frac{G {(n_{12}\dot a_2)} m_{2}}{2} + \frac{3 G {(n_{12}v_2)} {(n_{12}a_2)} m_{2}}{2 r_{12}} - \frac{9 G {(v_2a_2)} m_{2}}{2 r_{12}} + \frac{3 G {(n_{12}v_2)}^{3} m_{2}}{2 r_{12}^{2}} - \frac{3 G {(n_{12}v_2)} {v_2^2} m_{2}}{r_{12}^{2}}\Big]v_2^i + \Big[\frac{G^{2} m_{1} m_{2}}{2 r_{12}^{2}} + \frac{3 G {(n_{12}a_2)} m_{2}}{4} + \frac{3 G {(n_{12}v_2)}^{2} m_{2}}{4 r_{12}} - \frac{3 G {v_2^2} m_{2}}{2 r_{12}}\Big]a_2^i + \Big[\frac{G {(n_{12}v_2)} m_{2}}{2}\Big]\dot a_2^i - \Big[\frac{G m_2 r_{12}}{8}\Big]\ddot a_2^i\Big\}
$$

$$
(V_i)_1 = \Big[\frac{G m_{2}}{r_{12}}\Big]v_2^i
+\frac{1}{c^{2}}\Big\{\Big[- \frac{G^{2} m_{1} m_{2}}{r_{12}^{2}} - \frac{G {(n_{12}a_2)} m_{2}}{2} - \frac{G {(n_{12}v_2)}^{2} m_{2}}{2 r_{12}} + \frac{G {v_2^2} m_{2}}{r_{12}}\Big]v_2^i + \Big[- G {(n_{12}v_2)} m_{2}\Big]a_2^i + \Big[\frac{G r_{12} m_{2}}{2}\Big]\dot a_2^i\Big\}
$$

$$
\Big(\frac{dV_i}{dt}\Big)_1 = \Big[- \frac{G {(n_{12}v_1)} m_{2}}{r_{12}^{2}} + \frac{G {(n_{12}v_2)} m_{2}}{r_{12}^{2}}\Big]v_2^i + \Big[\frac{G m_{2}}{r_{12}}\Big]a_2^i
+\frac{1}{c^{2}}\Big\{\Big[\frac{2 G^{2} {(n_{12}v_1)} m_{1} m_{2}}{r_{12}^{3}} - \frac{2 G^{2} {(n_{12}v_2)} m_{1} m_{2}}{r_{12}^{3}} - \frac{G {(n_{12}\dot a_2)} m_{2}}{2} + \frac{G {(n_{12}v_1)} {(n_{12}a_2)} m_{2}}{2 r_{12}} - \frac{3 G {(n_{12}v_2)} {(n_{12}a_2)} m_{2}}{2 r_{12}} - \frac{G {(v_1a_2)} m_{2}}{2 r_{12}} + \frac{5 G {(v_2a_2)} m_{2}}{2 r_{12}} + \frac{3 G {(n_{12}v_1)} {(n_{12}v_2)}^{2} m_{2}}{2 r_{12}^{2}} - \frac{G {(n_{12}v_1)} {v_2^2} m_{2}}{r_{12}^{2}} - \frac{3 G {(n_{12}v_2)}^{3} m_{2}}{2 r_{12}^{2}} + \frac{2 G {(n_{12}v_2)} {v_2^2} m_{2}}{r_{12}^{2}} - \frac{G {(n_{12}v_2)} {(v_1v_2)} m_{2}}{r_{12}^{2}}\Big]v_2^i + \Big[- \frac{G^{2} m_{1} m_{2}}{r_{12}^{2}} - \frac{3 G {(n_{12}a_2)} m_{2}}{2} + \frac{G {(n_{12}v_1)} {(n_{12}v_2)} m_{2}}{r_{12}} - \frac{3 G {(n_{12}v_2)}^{2} m_{2}}{2 r_{12}} + \frac{2 G {v_2^2} m_{2}}{r_{12}} - \frac{G {(v_1v_2)} m_{2}}{r_{12}}\Big]a_2^i + \Big[\frac{G {(n_{12}v_1)} m_{2}}{2} - \frac{3 G {(n_{12}v_2)} m_{2}}{2}\Big]\dot a_2^i + \Big[\frac{G m_2 r_{12}}{2}\Big]\ddot a_2^i\Big\}
$$

$$
v_1^j(\partial_iV_j)_1 = \Big[- \frac{G {(v_1v_2)} m_{2}}{r_{12}^{2}}\Big]n_{12}^i
+\frac{1}{c^{2}}\Big\{\Big[\frac{G^{2} {(v_1v_2)} m_{1} m_{2}}{r_{12}^{3}} + \frac{G {(v_1\dot a_2)} m_{2}}{2} + \frac{G {(n_{12}v_2)} {(v_1a_2)} m_{2}}{r_{12}} + \frac{G {(v_1v_2)} {(n_{12}a_2)} m_{2}}{2 r_{12}} + \frac{3 G {(n_{12}v_2)}^{2} {(v_1v_2)} m_{2}}{2 r_{12}^{2}} - \frac{G {v_2^2} {(v_1v_2)} m_{2}}{r_{12}^{2}}\Big]n_{12}^i + \Big[- \frac{G {(v_1a_2)} m_{2}}{r_{12}} - \frac{G {(n_{12}v_2)} {(v_1v_2)} m_{2}}{r_{12}^{2}}\Big]v_2^i + \Big[- \frac{G {(v_1v_2)} m_{2}}{2 r_{12}}\Big]a_2^i\Big\}
$$

$$
(\hat W_{ij})_1v_1^j = \Big[- \frac{2 G^{2} {(n_{12}v_1)} m_{1} m_{2}}{r_{12}^{2}} + \frac{G^{2} {(n_{12}v_1)} m_{2}^{2}}{4 r_{12}^{2}}\Big]n_{12}^i + \Big[\frac{G^{2} m_{1} m_{2}}{r_{12}^{2}} - \frac{G^{2} m_{2}^{2}}{4 r_{12}^{2}} - \frac{G {v_2^2} m_{2}}{r_{12}}\Big]v_1^i + \Big[\frac{G {(v_1v_2)} m_{2}}{r_{12}}\Big]v_2^i
$$

$$
\Big(\frac{d\hat W_{ij}}{dt}\Big)_1v_1^j = \Big[\frac{8 G^{2} {(n_{12}v_1)}^{2} m_{1} m_{2}}{r_{12}^{3}} - \frac{G^{2} {(n_{12}v_1)}^{2} m_{2}^{2}}{r_{12}^{3}} - \frac{8 G^{2} {(n_{12}v_1)} {(n_{12}v_2)} m_{1} m_{2}}{r_{12}^{3}} + \frac{G^{2} {(n_{12}v_1)} {(n_{12}v_2)} m_{2}^{2}}{r_{12}^{3}} - \frac{2 G^{2} {v_1^2} m_{1} m_{2}}{r_{12}^{3}} + \frac{G^{2} {v_1^2} m_{2}^{2}}{4 r_{12}^{3}} + \frac{2 G^{2} {(v_1v_2)} m_{1} m_{2}}{r_{12}^{3}} - \frac{G^{2} {(v_1v_2)} m_{2}^{2}}{4 r_{12}^{3}}\Big]n_{12}^i + \Big[- \frac{4 G^{2} {(n_{12}v_1)} m_{1} m_{2}}{r_{12}^{3}} + \frac{3 G^{2} {(n_{12}v_1)} m_{2}^{2}}{4 r_{12}^{3}} + \frac{2 G^{2} {(n_{12}v_2)} m_{1} m_{2}}{r_{12}^{3}} - \frac{G^{2} {(n_{12}v_2)} m_{2}^{2}}{2 r_{12}^{3}} - \frac{2 G {(v_2a_2)} m_{2}}{r_{12}} + \frac{G {(n_{12}v_1)} {v_2^2} m_{2}}{r_{12}^{2}} - \frac{G {(n_{12}v_2)} {v_2^2} m_{2}}{r_{12}^{2}}\Big]v_1^i + \Big[\frac{2 G^{2} {(n_{12}v_1)} m_{1} m_{2}}{r_{12}^{3}} - \frac{G^{2} {(n_{12}v_1)} m_{2}^{2}}{4 r_{12}^{3}} + \frac{G {(v_1a_2)} m_{2}}{r_{12}} - \frac{G {(n_{12}v_1)} {(v_1v_2)} m_{2}}{r_{12}^{2}} + \frac{G {(n_{12}v_2)} {(v_1v_2)} m_{2}}{r_{12}^{2}}\Big]v_2^i + \Big[\frac{G {(v_1v_2)} m_{2}}{r_{12}}\Big]a_2^i
$$

$$
v_1^jv_1^k(\partial_i\hat W_{jk})_1 = \Big[\frac{2 G^{2} {(n_{12}v_1)}^{2} m_{1} m_{2}}{r_{12}^{3}} - \frac{G^{2} {(n_{12}v_1)}^{2} m_{2}^{2}}{r_{12}^{3}} - \frac{G^{2} {v_1^2} m_{1} m_{2}}{2 r_{12}^{3}} + \frac{G^{2} {v_1^2} m_{2}^{2}}{2 r_{12}^{3}} + \frac{G {v_1^2} {v_2^2} m_{2}}{r_{12}^{2}} - \frac{G {(v_1v_2)}^{2} m_{2}}{r_{12}^{2}}\Big]n_{12}^i + \Big[- \frac{3 G^{2} {(n_{12}v_1)} m_{1} m_{2}}{2 r_{12}^{3}} + \frac{G^{2} {(n_{12}v_1)} m_{2}^{2}}{2 r_{12}^{3}}\Big]v_1^i
$$

$$
(\hat R_i)_1 = \Big[- \frac{G^{2} {(n_{12}v_1)} m_{1} m_{2}}{2 r_{12}^{2}} - \frac{G^{2} {(n_{12}v_2)} m_{1} m_{2}}{2 r_{12}^{2}} + \frac{G^{2} {(n_{12}v_2)} m_{2}^{2}}{8 r_{12}^{2}}\Big]n_{12}^i + \Big[- \frac{3 G^{2} m_{1} m_{2}}{4 r_{12}^{2}}\Big]v_1^i + \Big[\frac{5 G^{2} m_{1} m_{2}}{4 r_{12}^{2}} - \frac{G^{2} m_{2}^{2}}{8 r_{12}^{2}}\Big]v_2^i
$$

$$
\Big(\frac{d\hat R_i}{dt}\Big)_1 = \Big[- \frac{G^{2} {(n_{12}a_1)} m_{1} m_{2}}{2 r_{12}^{2}} - \frac{G^{2} {(n_{12}a_2)} m_{1} m_{2}}{2 r_{12}^{2}} + \frac{G^{2} {(n_{12}a_2)} m_{2}^{2}}{8 r_{12}^{2}} + \frac{2 G^{2} {(n_{12}v_1)}^{2} m_{1} m_{2}}{r_{12}^{3}} - \frac{G^{2} {(n_{12}v_1)} {(n_{12}v_2)} m_{2}^{2}}{2 r_{12}^{3}} - \frac{2 G^{2} {(n_{12}v_2)}^{2} m_{1} m_{2}}{r_{12}^{3}} + \frac{G^{2} {(n_{12}v_2)}^{2} m_{2}^{2}}{2 r_{12}^{3}} - \frac{G^{2} {v_1^2} m_{1} m_{2}}{2 r_{12}^{3}} + \frac{G^{2} {v_2^2} m_{1} m_{2}}{2 r_{12}^{3}} - \frac{G^{2} {v_2^2} m_{2}^{2}}{8 r_{12}^{3}} + \frac{G^{2} {(v_1v_2)} m_{2}^{2}}{8 r_{12}^{3}}\Big]n_{12}^i + \Big[\frac{G^{2} {(n_{12}v_1)} m_{1} m_{2}}{r_{12}^{3}} - \frac{2 G^{2} {(n_{12}v_2)} m_{1} m_{2}}{r_{12}^{3}} + \frac{G^{2} {(n_{12}v_2)} m_{2}^{2}}{8 r_{12}^{3}}\Big]v_1^i + \Big[- \frac{2 G^{2} {(n_{12}v_1)} m_{1} m_{2}}{r_{12}^{3}} + \frac{G^{2} {(n_{12}v_1)} m_{2}^{2}}{4 r_{12}^{3}} + \frac{3 G^{2} {(n_{12}v_2)} m_{1} m_{2}}{r_{12}^{3}} - \frac{3 G^{2} {(n_{12}v_2)} m_{2}^{2}}{8 r_{12}^{3}}\Big]v_2^i + \Big[- \frac{3 G^{2} m_{1} m_{2}}{4 r_{12}^{2}}\Big]a_1^i + \Big[\frac{5 G^{2} m_{1} m_{2}}{4 r_{12}^{2}} - \frac{G^{2} m_{2}^{2}}{8 r_{12}^{2}}\Big]a_2^i
$$

$$
v_1^j(\partial_i\hat R_j)_1 = \Big[\frac{G^{2} {(n_{12}v_1)}^{2} m_{1} m_{2}}{2 r_{12}^{3}} + \frac{G^{2} {(n_{12}v_1)} {(n_{12}v_2)} m_{1} m_{2}}{2 r_{12}^{3}} - \frac{G^{2} {(n_{12}v_1)} {(n_{12}v_2)} m_{2}^{2}}{2 r_{12}^{3}} + \frac{7 G^{2} {v_1^2} m_{1} m_{2}}{8 r_{12}^{3}} - \frac{9 G^{2} {(v_1v_2)} m_{1} m_{2}}{8 r_{12}^{3}} + \frac{G^{2} {(v_1v_2)} m_{2}^{2}}{4 r_{12}^{3}}\Big]n_{12}^i + \Big[- \frac{3 G^{2} {(n_{12}v_1)} m_{1} m_{2}}{8 r_{12}^{3}} + \frac{G^{2} {(n_{12}v_2)} m_{1} m_{2}}{4 r_{12}^{3}} + \frac{G^{2} {(n_{12}v_2)} m_{2}^{2}}{8 r_{12}^{3}}\Big]v_1^i + \Big[- \frac{5 G^{2} {(n_{12}v_1)} m_{1} m_{2}}{8 r_{12}^{3}} + \frac{G^{2} {(n_{12}v_1)} m_{2}^{2}}{8 r_{12}^{3}}\Big]v_2^i
$$

$$
(\partial_i\hat X)_1 = \Big[- \frac{2 G^{3} m_{1} m_{2}^{2}}{r_{12}^{4}} - \frac{G^{3} m_{2}^{3}}{4 r_{12}^{4}} - \frac{G^{2} {(n_{12}a_1)} m_{1} m_{2}}{4 r_{12}^{2}} + \frac{G^{2} {(n_{12}a_2)} m_{1} m_{2}}{r_{12}^{2}} + \frac{G^{2} {(n_{12}a_2)} m_{2}^{2}}{r_{12}^{2}} + \frac{9 G^{2} {(n_{12}v_1)}^{2} m_{1} m_{2}}{2 r_{12}^{3}} - \frac{8 G^{2} {(n_{12}v_1)} {(n_{12}v_2)} m_{1} m_{2}}{r_{12}^{3}} + \frac{9 G^{2} {(n_{12}v_2)}^{2} m_{1} m_{2}}{2 r_{12}^{3}} - \frac{G^{2} {(n_{12}v_2)}^{2} m_{2}^{2}}{2 r_{12}^{3}} - \frac{2 G^{2} {v_2^2} m_{1} m_{2}}{r_{12}^{3}} + \frac{G^{2} {v_2^2} m_{2}^{2}}{4 r_{12}^{3}} + \frac{7 G^{2} {(v_1v_2)} m_{1} m_{2}}{4 r_{12}^{3}}\Big]n_{12}^i + \Big[- \frac{5 G^{2} {(n_{12}v_1)} m_{1} m_{2}}{2 r_{12}^{3}} + \frac{3 G^{2} {(n_{12}v_2)} m_{1} m_{2}}{r_{12}^{3}}\Big]v_1^i + \Big[\frac{5 G^{2} {(n_{12}v_1)} m_{1} m_{2}}{4 r_{12}^{3}} - \frac{5 G^{2} {(n_{12}v_2)} m_{1} m_{2}}{2 r_{12}^{3}} + \frac{G^{2} {(n_{12}v_2)} m_{2}^{2}}{4 r_{12}^{3}}\Big]v_2^i + \Big[\frac{G^{2} m_{1} m_{2}}{4 r_{12}^{2}}\Big]a_1^i + \Big[- \frac{G^{2} m_{1} m_{2}}{2 r_{12}^{2}} - \frac{G^{2} m_{2}^{2}}{2 r_{12}^{2}}\Big]a_2^i
$$


$\hat W_{ij}$ 自体の正則化値（$P_i$ の $\hat W_{ij}a_1^j$ に必要）は，$(\partial_{1i}\partial_{2j}g)_1 = \frac{2n_{12}^in_{12}^j-\delta_{ij}}{2r_{12}^2}$（(5.9) で $r_1\to0$，$S\to2r_{12}$，$\boldsymbol{n}_2\to\boldsymbol{n}_{12}$，$\boldsymbol{n}_1$ の 1 次は角度平均で消える）から

$$
(\hat W_{ij})_1 = \frac{Gm_2(v_2^iv_2^j-\delta_{ij}v_2^2)}{r_{12}}-\frac{G^2m_2^2}{4r_{12}^2}\left(\delta_{ij}-n_{12}^in_{12}^j\right)-\frac{G^2m_1m_2}{r_{12}^2}\left(2n_{12}^in_{12}^j-\delta_{ij}\right).
$$

$(\partial_i\hat X)_1$ の内訳（(7.2) の各項，$c^0$ の係数として）：

| ソース項 | $(\partial_i\hat X)_1$ への寄与 |
|---|---|
| $-4\pi GV\sigma_{kk}$ | $\Big[- \frac{G^{2} {v_2^2} m_{1} m_{2}}{r_{12}^{3}}\Big]n_{12}^i$ |
| $2V_i\partial_t\partial_iV$ | $\Big[- \frac{9 G^{2} {(n_{12}v_1)} {(n_{12}v_2)} m_{1} m_{2}}{r_{12}^{3}} - \frac{6 G^{2} {(n_{12}v_2)}^{2} m_{2}^{2}}{r_{12}^{3}} + \frac{G^{2} {v_2^2} m_{2}^{2}}{r_{12}^{3}} + \frac{2 G^{2} {(v_1v_2)} m_{1} m_{2}}{r_{12}^{3}}\Big]n_{12}^i + \Big[\frac{5 G^{2} {(n_{12}v_2)} m_{1} m_{2}}{2 r_{12}^{3}}\Big]v_1^i + \Big[\frac{5 G^{2} {(n_{12}v_1)} m_{1} m_{2}}{2 r_{12}^{3}} + \frac{3 G^{2} {(n_{12}v_2)} m_{2}^{2}}{r_{12}^{3}}\Big]v_2^i$ |
| $V\partial_t^2V$ | $\Big[- \frac{G^{2} {(n_{12}a_1)} m_{1} m_{2}}{4 r_{12}^{2}} + \frac{G^{2} {(n_{12}a_2)} m_{1} m_{2}}{r_{12}^{2}} + \frac{G^{2} {(n_{12}a_2)} m_{2}^{2}}{r_{12}^{2}} + \frac{G^{2} {(n_{12}v_1)}^{2} m_{1} m_{2}}{2 r_{12}^{3}} + \frac{4 G^{2} {(n_{12}v_2)}^{2} m_{1} m_{2}}{r_{12}^{3}} + \frac{3 G^{2} {(n_{12}v_2)}^{2} m_{2}^{2}}{r_{12}^{3}} - \frac{G^{2} {v_2^2} m_{1} m_{2}}{r_{12}^{3}} - \frac{G^{2} {v_2^2} m_{2}^{2}}{2 r_{12}^{3}}\Big]n_{12}^i + \Big[- \frac{G^{2} {(n_{12}v_1)} m_{1} m_{2}}{2 r_{12}^{3}}\Big]v_1^i + \Big[- \frac{2 G^{2} {(n_{12}v_2)} m_{1} m_{2}}{r_{12}^{3}} - \frac{3 G^{2} {(n_{12}v_2)} m_{2}^{2}}{2 r_{12}^{3}}\Big]v_2^i + \Big[\frac{G^{2} m_{1} m_{2}}{4 r_{12}^{2}}\Big]a_1^i + \Big[- \frac{G^{2} m_{1} m_{2}}{2 r_{12}^{2}} - \frac{G^{2} m_{2}^{2}}{2 r_{12}^{2}}\Big]a_2^i$ |
| $\tfrac32(\partial_tV)^2$ | $\Big[- \frac{3 G^{2} {(n_{12}v_1)} {(n_{12}v_2)} m_{1} m_{2}}{r_{12}^{3}} + \frac{3 G^{2} {(n_{12}v_2)}^{2} m_{2}^{2}}{2 r_{12}^{3}} - \frac{3 G^{2} {v_2^2} m_{2}^{2}}{4 r_{12}^{3}} + \frac{3 G^{2} {(v_1v_2)} m_{1} m_{2}}{4 r_{12}^{3}}\Big]n_{12}^i + \Big[\frac{3 G^{2} {(n_{12}v_2)} m_{1} m_{2}}{2 r_{12}^{3}}\Big]v_1^i + \Big[\frac{3 G^{2} {(n_{12}v_1)} m_{1} m_{2}}{4 r_{12}^{3}} - \frac{3 G^{2} {(n_{12}v_2)} m_{2}^{2}}{4 r_{12}^{3}}\Big]v_2^i$ |
| $-2\partial_iV_j\partial_jV_i$ | $\Big[\frac{4 G^{2} {(n_{12}v_1)} {(n_{12}v_2)} m_{1} m_{2}}{r_{12}^{3}} - \frac{2 G^{2} {(n_{12}v_2)}^{2} m_{2}^{2}}{r_{12}^{3}} + \frac{G^{2} {v_2^2} m_{2}^{2}}{r_{12}^{3}} - \frac{G^{2} {(v_1v_2)} m_{1} m_{2}}{r_{12}^{3}}\Big]n_{12}^i + \Big[- \frac{G^{2} {(n_{12}v_2)} m_{1} m_{2}}{r_{12}^{3}}\Big]v_1^i + \Big[- \frac{2 G^{2} {(n_{12}v_1)} m_{1} m_{2}}{r_{12}^{3}} + \frac{G^{2} {(n_{12}v_2)} m_{2}^{2}}{r_{12}^{3}}\Big]v_2^i$ |
| $\hat W^\mathrm{C}_{ij}\partial_{ij}V$ | $\Big[\frac{4 G^{2} {(n_{12}v_1)}^{2} m_{1} m_{2}}{r_{12}^{3}} + \frac{G^{2} {(n_{12}v_2)}^{2} m_{1} m_{2}}{2 r_{12}^{3}} + \frac{3 G^{2} {(n_{12}v_2)}^{2} m_{2}^{2}}{r_{12}^{3}} - \frac{G^{2} {v_2^2} m_{2}^{2}}{2 r_{12}^{3}}\Big]n_{12}^i + \Big[- \frac{2 G^{2} {(n_{12}v_1)} m_{1} m_{2}}{r_{12}^{3}}\Big]v_1^i + \Big[- \frac{G^{2} {(n_{12}v_2)} m_{1} m_{2}}{2 r_{12}^{3}} - \frac{3 G^{2} {(n_{12}v_2)} m_{2}^{2}}{2 r_{12}^{3}}\Big]v_2^i$ |
| $\hat W^\mathrm{NC}_{ij}\partial_{ij}V$ | $\Big[- \frac{2 G^{3} m_{1} m_{2}^{2}}{r_{12}^{4}} - \frac{G^{3} m_{2}^{3}}{4 r_{12}^{4}}\Big]n_{12}^i$ |

$X_6^\mathrm{NC}$ 以外は (5.8)・(5.10) の初等関数表示の解を局所展開して得た．$X_6^\mathrm{NC}$（$G^3$）は §7.3 で求める．

### 7.3 $\hat X$ の 3 次非線形項 $\hat W^\mathrm{NC}_{ij}\partial_{ij}V$

$\hat W^\mathrm{NC}_{ij}$ は (7.1) の $G^2$ 部分，$\partial_{ij}V = \sum_bGm_b\left[\mathrm{Pf}\frac{3n_b^in_b^j-\delta_{ij}}{r_b^3}-\frac{4\pi}{3}\delta_{ij}\delta_b\right]$．

**超関数部分．** $b=2$：$\Delta^{-1}\!\left[-\frac{4\pi}{3}Gm_2(\hat W^\mathrm{NC}_{kk})_2\delta_2\right] = \frac{Gm_2(\hat W^\mathrm{NC}_{kk})_2}{3r_2}$，$(\hat W^\mathrm{NC}_{kk})_2=-\frac{G^2(m_1^2-2m_1m_2)}{2r_{12}^2}$ より $(\partial_i\cdot)_1 = \frac{G^3m_2(m_1^2-2m_1m_2)}{6r_{12}^4}n_{12}^i$．$b=1$ は自己場で 0．

**純自己項．** $\hat W^\mathrm{NC}$ の $m_2^2$ 部分 × $b=2$：$\frac{\delta_{ij}-n_2^in_2^j}{4r_2^2}\cdot\frac{3n_2^in_2^j-\delta_{ij}}{r_2^3} = -\frac{1}{2r_2^5}$，$\Delta^{-1}r^{-5}=\frac{r^{-3}}{6}$ より $\hat X\ni\frac{G^3m_2^3}{12r_2^3}$，勾配 $-\frac{G^3m_2^3}{4r_{12}^4}n_{12}^i$．$m_1^2$ 部分 × $b=1$ は自己場で 0．

**混合項．** 残り 4 種は (5.6) で直接積分する．軸対称性から結果は $\boldsymbol{n}_{12}$ 方向で，$I := -\frac{1}{4\pi}\mathrm{Pf}\!\int d^3x\,S\,\frac{(\boldsymbol{n}_1\cdot\boldsymbol{n}_{12})}{r_1^2}$（$r_{12}=1$）とおく．$S$ は $r_1,r_2$ の有理関数になる（$\boldsymbol{n}_1\cdot\boldsymbol{n}_{12} = \frac{r_2^2-r_1^2-1}{2r_1}$，$\boldsymbol{n}_2\cdot\boldsymbol{n}_{12}=\frac{r_2^2+1-r_1^2}{2r_2}$，$\boldsymbol{n}_1\cdot\boldsymbol{n}_2=\frac{r_1^2+r_2^2-1}{2r_1r_2}$）．双極座標 $d^3x = 2\pi r_1r_2\,dr_1dr_2$（$|r_1-r_2|\le1\le r_1+r_2$）で，領域を $r_1<r_2$ と $r_2<r_1$ に分け，前者は $r_1$，後者は $r_2$ を外側変数として内側を解析積分し，$r\to0$ の Laurent 展開から (5.5) の有限部分をとった（[`pf_bipolar.py`](pn2_scripts/pf_bipolar.py)，[`xg3.py`](pn2_scripts/xg3.py)；40 桁の数値積分で有理数を同定，$\ln\epsilon$ 項はすべて 0）．

| | 係数 | 被積分関数 $S$ | $I$ |
|---|---|---|---|
| A | $-G^3m_1m_2^2$ | $\dfrac{1-3(n_1n_2)^2}{4r_1^3r_2^2}$ | $0$ |
| B | $-G^3m_1^2m_2$ | $\dfrac{1-3(n_1n_2)^2}{4r_1^2r_2^3}$ | $\dfrac1{15}$ |
| C | $-2G^3m_1^2m_2$ | $\partial_{1i}\partial_{2j}g\,\dfrac{3n_1^in_1^j-\delta_{ij}}{r_1^3}$ | $\dfrac1{20}$ |
| D | $-2G^3m_1m_2^2$ | $\partial_{1i}\partial_{2j}g\,\dfrac{3n_2^in_2^j-\delta_{ij}}{r_2^3}$ | $\dfrac56$ |

合計（$r_{12}$ を戻す）：

$$
\big(\partial_i\hat X^{(G^3)}\big)_1 = \frac{G^3n_{12}^i}{r_{12}^4}\Big[\underbrace{-\tfrac1{15}-\tfrac{2}{20}+\tfrac16}_{=0}\,m_1^2m_2+\underbrace{\left(-2\cdot\tfrac56-\tfrac13\right)}_{=-2}m_1m_2^2-\tfrac14m_2^3\Big]
= -\frac{G^3m_2^2(8m_1+m_2)}{4r_{12}^4}n_{12}^i.
$$

（同じ積分器で $\int r_1^{-2}r_2^{-2}d^3x=\pi^3/r_{12}$（Riesz 公式）と $\int n_1^k r_1^{-3}r_2^{-1}d^3x = -2\pi n_{12}^k/r_{12}$（解析計算）を再現することを確認した．）

### 7.4 組み立てとオーダー縮約

(4.3)・(4.4) に §7.2 の値を入れ，$\boldsymbol{a}_1$ について解く．$dP_i/dt = \frac{\partial P_i}{\partial v^j}a_1^j+\sum_U\frac{\partial P_i}{\partial U}\frac{d(U)_1}{dt}$ で，$\frac{\partial P_i}{\partial v^j} = \delta_{ij}+c^{-2}M^{(2)}_{ij}+c^{-4}M^{(4)}_{ij}$ だから $\boldsymbol a_1 = (1-c^{-2}M^{(2)}+c^{-4}[(M^{(2)})^2-M^{(4)}])(\boldsymbol F-\cdots)$ と逐次的に解ける．ポテンシャル中の加速度は

$$
\boldsymbol a_1 = -\frac{Gm_2}{r_{12}^2}\boldsymbol n_{12}+\frac{1}{c^2}\boldsymbol a_1^\mathrm{1PN},\quad
\boldsymbol a_2 = \frac{Gm_1}{r_{12}^2}\boldsymbol n_{12}+\frac{1}{c^2}\boldsymbol a_2^\mathrm{1PN},\quad
\dot{\boldsymbol a}_2 = \frac{Gm_1}{r_{12}^3}\big[\boldsymbol v_{12}-3(n_{12}v_{12})\boldsymbol n_{12}\big],
$$

$$
\ddot{\boldsymbol a}_2 = \frac{Gm_1}{r_{12}^4}\Big[\Big(\frac{2G(m_1+m_2)}{r_{12}}+15(n_{12}v_{12})^2-3v_{12}^2\Big)\boldsymbol n_{12}-6(n_{12}v_{12})\boldsymbol v_{12}\Big]
$$

（$\boldsymbol a^\mathrm{1PN}$ は (6.3) の 2 体版．$c^{-4}$ の係数中では Newton 値で十分）で置き換える．$\dot{\boldsymbol a}_2$，$\ddot{\boldsymbol a}_2$ は Newton 運動方程式の時間微分で，$\dot{\boldsymbol n}_{12} = (\boldsymbol v_{12}-(n_{12}v_{12})\boldsymbol n_{12})/r_{12}$，$\dot r_{12}=(n_{12}v_{12})$ を使った．

### 7.5 結果：調和座標の 2PN 運動方程式（2 体）

$$
\boxed{
\begin{aligned}
\boldsymbol a_1 ={}& -\frac{Gm_2}{r_{12}^2}\boldsymbol n_{12}\\
&+\frac{1}{c^2}\Big\{\Big[\frac{5G^2m_1m_2}{r_{12}^3}+\frac{4G^2m_2^2}{r_{12}^3}+\frac{Gm_2}{r_{12}^2}\Big(\frac32(n_{12}v_2)^2-v_1^2+4(v_1v_2)-2v_2^2\Big)\Big]\boldsymbol n_{12}
+\frac{Gm_2}{r_{12}^2}\big(4(n_{12}v_1)-3(n_{12}v_2)\big)\boldsymbol v_{12}\Big\}\\
&+\frac{1}{c^4}\Big\{\Big[-\frac{57G^3m_1^2m_2}{4r_{12}^4}-\frac{69G^3m_1m_2^2}{2r_{12}^4}-\frac{9G^3m_2^3}{r_{12}^4}\\
&\qquad+\frac{Gm_2}{r_{12}^2}\Big(-\frac{15}{8}(n_{12}v_2)^4+\frac32(n_{12}v_2)^2v_1^2-6(n_{12}v_2)^2(v_1v_2)-2(v_1v_2)^2+\frac92(n_{12}v_2)^2v_2^2+4(v_1v_2)v_2^2-2v_2^4\Big)\\
&\qquad+\frac{G^2m_1m_2}{r_{12}^3}\Big(\frac{39}{2}(n_{12}v_1)^2-39(n_{12}v_1)(n_{12}v_2)+\frac{17}{2}(n_{12}v_2)^2-\frac{15}{4}v_1^2-\frac52(v_1v_2)+\frac54v_2^2\Big)\\
&\qquad+\frac{G^2m_2^2}{r_{12}^3}\Big(2(n_{12}v_1)^2-4(n_{12}v_1)(n_{12}v_2)-6(n_{12}v_2)^2-8(v_1v_2)+4v_2^2\Big)\Big]\boldsymbol n_{12}\\
&\quad+\Big[\frac{G^2m_2^2}{r_{12}^3}\big(-2(n_{12}v_1)-2(n_{12}v_2)\big)+\frac{G^2m_1m_2}{r_{12}^3}\Big(-\frac{63}{4}(n_{12}v_1)+\frac{55}{4}(n_{12}v_2)\Big)\\
&\qquad+\frac{Gm_2}{r_{12}^2}\Big(-6(n_{12}v_1)(n_{12}v_2)^2+\frac92(n_{12}v_2)^3+(n_{12}v_2)v_1^2-4(n_{12}v_1)(v_1v_2)\\
&\qquad\qquad+4(n_{12}v_2)(v_1v_2)+4(n_{12}v_1)v_2^2-5(n_{12}v_2)v_2^2\Big)\Big]\boldsymbol v_{12}\Big\}+\mathcal{O}(c^{-5}).
\end{aligned}}\tag{7.3}
$$

$\boldsymbol a_2$ は $1\leftrightarrow2$ の入れ替え（$\boldsymbol n_{12}\to-\boldsymbol n_{12}$，$\boldsymbol v_{12}\to-\boldsymbol v_{12}$）で得る．

(7.3) は，§7.1–7.4 を計算機代数で組み立てた結果を，Blanchet, Living Rev. Relativ. 17, 2 (2014), arXiv:1310.1528 の式 (203)（Damour & Deruelle 1981；Blanchet, Faye & Ponsot 1998 の結果）と成分ごとに記号的に比較し，$c^0$，$c^{-2}$，$c^{-4}$ のすべてで差が恒等的に 0 であることを確認したものである（[`assemble.py`](pn2_scripts/assemble.py)）．
さらに相対加速度の $G^3$ 部分は $\boldsymbol a_1-\boldsymbol a_2\ni-\frac{G^3M^3}{c^4r^4}\big(9+\frac{87}{4}\nu\big)\boldsymbol n$（$M=m_1+m_2$，$\nu=m_1m_2/M^2$）となり，よく知られた相対運動の式とも整合する．

---

## 8. 検証のまとめ

1. **LL 恒等式 (2.1)–(2.2)**：ランダム計量で全成分厳密に一致（`ll_identity.py`）．
2. **$\Lambda$ の展開 (3.6)–(3.8)**：(2.5) から機械的に再計算（`lam_pieces.py`，`l00ii.py`）．これから (3.10)–(3.12) を導いた（`xsrc.py` で $\hat X$ のソースが恒等的に一致）．
3. **計量 (3.5)**：(3.3) から $-g$，$g^{\alpha\beta}$，$g_{\alpha\beta}$ を級数展開して確認．
4. **ラグランジアン (4.2)**：(3.5) を (4.1) に代入して確認（`geodesic.py`）．
5. **Poisson 解 (5.8)–(5.10)**：正則化値・勾配を有限部分積分 (5.6) と独立に比較（`check_sol.py`）．
6. **1PN $N$ 体**：式 (4) と $10^{-16}$ で一致（`eih_check.py`）．
7. **2PN 2 体**：(7.3) が文献式と記号的に完全一致（`assemble.py`）．
   途中，$\hat R_i$ のコンパクト項で粒子 2 の位置の値を取り違える実装ミスがあり，差が $\hat R_i$ のコンパクト項の寄与とちょうど一致したことから特定・修正した．

---

## 9. $N\ge3$ の 2PN に向けて

(7.3) をペアごとに足し合わせる「pairwise 2PN」は $N\ge3$ では厳密でない．本稿の枠組み（§3–§5）は $N$ によらないので，$N$ 体 2PN に必要なのは §7 の点質量計算の一般化で，追加で現れるのは次の項である．

1. **$G^2$ の 3 体項**：$\hat W^\mathrm{NC}_{ij}$，$\hat R_i$ の非コンパクト部分，$\hat X$ の 2 次ソース（$X_2$–$X_5$）は $D,E,F$（(5.8)）の $a,b$ が粒子 $a$ 以外の 2 粒子 $b\neq c$ の組を走る．$g_{bc}=\ln(r_b+r_c+r_{bc})$ を $\boldsymbol x=\boldsymbol y_a$ で評価するので，$\ln(r_{ab}+r_{ac}+r_{bc})$ とその微分（分母に $r_{ab}+r_{ac}+r_{bc}$）を含む初等関数表示になる．
2. **$V$，$V_i$ の 1PN・2PN 部分**：(5.3) の $(V)_b$，$(V_i)_b$，$(\hat W_{kk})_b$ に他の全粒子からの寄与が入る（積の形で初等関数表示）．
3. **$G^3$ 項**：$\hat X$ の $\hat W^\mathrm{NC}_{ij}\partial_{ij}V$ で，$\hat W^\mathrm{NC}$ を作る 2 粒子 $(b,c)$ と $\partial_{ij}V$ の粒子 $d$，評価点 $a$ が最大 4 つの異なる点になる．$N=3$ では最大 3 点で，§7.3 と同種の有限部分積分（軸対称でなくなる）を解く必要がある．
   3 体の 2PN ハミルトニアンは ADM ゲージで初等関数表示が知られている（Schäfer 1987；Lousto & Nakano 2008, Class. Quantum Grav. 25, 195019）ので，調和座標でも初等関数表示に帰着すると期待される．Fokker 作用の方法（Bernard et al. 2016）を使うと $G^3$ の静的項は $\int V^3\Delta V$ 型に積分でき，見通しがよい．

---

## 10. 参考文献

- L. D. Landau & E. M. Lifshitz, *The Classical Theory of Fields*, §96.
- E. Poisson & C. M. Will, *Gravity: Newtonian, Post-Newtonian, Relativistic*, Cambridge UP (2014), Ch. 6–9.
- L. Blanchet, G. Faye & B. Ponsot, "Gravitational field and equations of motion of compact binaries to 5/2 post-Newtonian order", Phys. Rev. D 58, 124002 (1998), [arXiv:gr-qc/9804079](https://arxiv.org/abs/gr-qc/9804079).
- L. Blanchet, "Gravitational Radiation from Post-Newtonian Sources and Inspiralling Compact Binaries", Living Rev. Relativ. 17, 2 (2014), [arXiv:1310.1528](https://arxiv.org/abs/1310.1528)，式 (203)（v6 では式 (339)．エネルギーは式 (340)，3PN までのラグランジアンは式 (343)）．
- L. Blanchet & G. Faye, "Hadamard regularization", J. Math. Phys. 41, 7675 (2000), [arXiv:gr-qc/0004008](https://arxiv.org/abs/gr-qc/0004008).
- T. Damour & N. Deruelle, Phys. Lett. A 87, 81 (1981).
- V. A. Fock, *The Theory of Space, Time and Gravitation* (1959)（関数 $\ln(r_1+r_2+r_{12})$）．
- S. F. Portegies Zwart et al., "Chaos in self-gravitating many-body systems", A&A (2022), [arXiv:2109.11012](https://arxiv.org/abs/2109.11012)，式 (4)．
- C. M. Lousto & H. Nakano, Class. Quantum Grav. 25, 195019 (2008), [arXiv:0710.5542](https://arxiv.org/abs/0710.5542).
- L. Bernard, L. Blanchet, A. Bohé, G. Faye & S. Marsat, Phys. Rev. D 93, 084037 (2016), [arXiv:1512.02876](https://arxiv.org/abs/1512.02876).
