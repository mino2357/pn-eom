# 調和ゲージの Fokker 作用による $N$ 体 2PN ラグランジアン

[`2pn_derivation.md`](2pn_derivation.md) では「計量 → 測地線」の順で 2 体 2PN 運動方程式を導いた．本稿は同じ結果を **作用から** 導き直し，$N$ 体（特に 3 体）へ拡張する．3PN・4PN へ進むための共通の枠組みでもある．

用語：本稿では，初等関数（有理式・べき根・対数）だけで書けることを **初等関数表示**，収束する有限次元積分で関数として定義されることを **定義積分による表示** と呼ぶ．

| 結果 | 検証 |
|---|---|
| $N$ 体 2PN ラグランジアン (5.1)–(5.6) | 2 体で Euler–Lagrange 方程式が `2pn_derivation.md` 式 (7.3) と厳密に一致 |
| 3 体の速度依存項 | Lorentz ブースト共変性：残差が $c^{-6}$ で減少 |
| $G^3$ の 3 体項 $\mathcal K$ は初等関数表示をもつ：式 (6.3) | 259 個の三角形で残差 $10^{-9}$，3-4-5 三角形で厳密値と一致（解析的証明は未実施） |
| 保存エネルギー | 2PN 運動方程式で $c^{-6}$ の精度で保存 |
| Chu (2009) の $n$ 体ラグランジアンとの関係 | 2 体部分は座標変換 (7.1) で一致 |

スクリプトは [`pn2_scripts/fokker/`](pn2_scripts/fokker/)，[`pn2_scripts/chu/`](pn2_scripts/chu/)，計算コードは [`../sims/three_body/`](../sims/three_body/)．

---

## 1. 作用

gothic 計量 $\mathfrak g^{\alpha\beta}=\sqrt{-g}g^{\alpha\beta}$，その逆行列 $\mathfrak g_{\alpha\beta}$ を用いる．Einstein–Hilbert 作用から全微分を落とし，調和ゲージのゲージ固定項 $-\tfrac12 g_{\mu\nu}\Gamma^\mu\Gamma^\nu$（$\Gamma^\mu=g^{\rho\sigma}\Gamma^\mu_{\rho\sigma}=-\partial_\nu\mathfrak g^{\mu\nu}/\sqrt{-g}$）を加えた作用は（Bernard, Blanchet, Bohé, Faye & Marsat, Phys. Rev. D 93, 084037 (2016), arXiv:1512.02876, 式 (2.2)）

$$
S=\int dt\,(L_g+L_m),\qquad L_g=\frac{c^4}{32\pi G}\int d^3x\,\mathcal L,\qquad L_m=-\sum_a m_ac^2\sqrt{-g_{\mu\nu}(y_a)v_a^\mu v_a^\nu/c^2},
$$

$$
\mathcal L=-\frac12\Big(\mathfrak g_{\alpha\mu}\mathfrak g_{\beta\nu}-\frac12\mathfrak g_{\alpha\beta}\mathfrak g_{\mu\nu}\Big)\mathfrak g^{\rho\sigma}\partial_\rho\mathfrak g^{\alpha\beta}\partial_\sigma\mathfrak g^{\mu\nu}
+\mathfrak g_{\alpha\beta}\big(\partial_\mu\mathfrak g^{\alpha\nu}\partial_\nu\mathfrak g^{\beta\mu}-\partial_\mu\mathfrak g^{\alpha\mu}\partial_\nu\mathfrak g^{\beta\nu}\big). \tag{1.1}
$$

最後の項がゲージ固定項である．この作用の場の方程式は緩和 Einstein 方程式（`2pn_derivation.md` 式 (2.4)）で，その解は調和条件を満たす．

**Fokker 作用**：場の方程式の解 $h[y_a]$ を $S$ に代入して得られる，粒子の軌道だけの汎関数．$S$ は解のまわりで停留するので，近似解 $\bar h=h-\delta h$ を代入したときの誤差は $\delta h$ の 2 次である：

$$
S[\bar h]=S[h]+\mathcal O(\delta h^2). \tag{1.2}
$$

場の 2 次形式は $\tfrac12(h^{00}+h^{ii})^2-2(h^{0i})^2+(h^{ij})^2-(h^{ii})^2$ の形（に微分が付いたもの）なので，2PN（誤差 $\mathcal O(c^{-6})$）には

$$
h^{00}+h^{ii}\ \text{を}\ c^{-4}\ \text{まで},\qquad h^{0i}\ \text{を}\ c^{-3}\ \text{まで},\qquad h^{ij}\ \text{を}\ c^{-4}\ \text{まで} \tag{1.3}
$$

知れば足りる．すなわち $V$（1PN 精度），$V_i$，$\hat W_{ij}$ だけでよく，測地線の方法で最も重かった $\hat X$，$\hat R_i$ は不要になる．

## 2. PN 展開

切り詰めた場 $\bar h^{00}+\bar h^{ii}=-4V/c^2-8V^2/c^4$，$\bar h^{0i}=-4V_i/c^3$，$\bar h^{ij}=-4(\hat W_{ij}-\tfrac12\delta_{ij}\hat W)/c^4$ を (1.1) に代入する（[`action_pn.py`](pn2_scripts/fokker/action_pn.py)）．$\mathcal L=c^{-4}\mathcal L_4+c^{-6}\mathcal L_6+c^{-8}\mathcal L_8$ として，空間・時間の全微分を除くと

$$
\begin{aligned}
\mathcal L_4&=-4\,\partial_kV\partial_kV,\qquad
\mathcal L_6=4(\partial_tV)^2+16\,\partial_iV_j\partial_iV_j,\\
\mathcal L_8&=64V^2\partial_kV\partial_kV+16V(\partial_tV)^2+16V\partial_kV\partial_k\hat W+8\hat W\partial_kV\partial_kV+16\hat W_{ij}\partial_iV\partial_jV\\
&\quad-64V(\partial_iV_i)^2-32V(\partial_iV_j-\partial_jV_i)^2+32V_i\partial_iV\partial_tV-64V_j\partial_iV\partial_iV_j-16(\partial_tV_i)^2\\
&\quad-8\,\partial_k\hat W_{ij}\partial_k\hat W_{ij}+4\,\partial_k\hat W\partial_k\hat W.
\end{aligned}\tag{2.1}
$$

（$\mathcal L_6$ の $32\partial_tV\partial_iV_i-32\partial_iV\partial_tV_i$ と，$\mathcal L_8$ の $-32\partial_tV_i\partial_j\hat W_{ij}+32\partial_jV_i\partial_t\hat W_{ij}$ は部分積分で相殺する．）

質点側は，切り詰めた $\bar h$ から作った計量 $g_{00}=-1+2V/c^2-2V^2/c^4+(-4V\hat W-4V^3+8V_iV_i)/c^6$，$g_{0i}=-4V_i/c^3+8VV_i/c^5$，$g_{ij}=\delta_{ij}(1+2V/c^2+2V^2/c^4)+4\hat W_{ij}/c^4$ を使って（[`matter_trunc.py`](pn2_scripts/fokker/matter_trunc.py)）

$$
\frac{L_a}{m_a}=-c^2+\frac{v^2}{2}+V+\frac1{c^2}\Big(\frac{v^4}8+\frac32Vv^2-\frac12V^2-4V_iv^i\Big)
+\frac1{c^4}\Big(\frac{v^6}{16}+\frac78Vv^4+\frac94V^2v^2-\frac52V^3-2V\hat W-2(V_iv^i)v^2+4VV_iv^i+4V_iV_i+2\hat W_{ij}v^iv^j\Big). \tag{2.2}
$$

**場の方程式の再現**：(2.1)・(2.2) を $V,V_i,\hat W_{ij}$ で変分すると $\Box V=-4\pi G\sigma$（1PN 精度），$\Delta V_i=-4\pi G\sigma_i$，$\Delta(\hat W_{ij}-\tfrac12\delta_{ij}\hat W)=-4\pi G\sigma_{ij}-\partial_iV\partial_jV+\tfrac12\delta_{ij}\partial_kV\partial_kV$ が出る．これは `2pn_derivation.md` §3.4 と一致する．

## 3. 作用の還元

$V=V_0+c^{-2}V_2$（$V_0=\sum_bGm_b/r_b$）とおき，場の方程式を使って体積積分を粒子上の量に書き換える．

**$c^0$**：$-\frac1{8\pi G}\int(\partial V_0)^2=\frac1{8\pi G}\int V_0\Delta V_0=-\frac12\sum_am_a(V_0)_a$．

**$c^{-2}$**：$V_2$ を含む項は $\sum_am_aV_2(y_a)-\frac1{4\pi G}\int\partial V_0\cdot\partial V_2=0$ と相殺する（停留性）．残りは $\int\partial_iV_j\partial_iV_j=4\pi G\sum m_av_a^j(V_j)_a$ と

$$
\int\partial_t r_a^{-1}\,\partial_t r_b^{-1}\,d^3x=v_a^iv_b^j\partial_{ai}\partial_{bj}\!\int\!\frac{d^3x}{r_ar_b}=v_a^iv_b^j\partial_{ai}\partial_{bj}(-2\pi r_{ab})=\frac{2\pi}{r_{ab}}\big[(v_av_b)-(n_{ab}v_a)(n_{ab}v_b)\big]
$$

で決まり，EIH ラグランジアン (5.2) になる．

**$c^{-4}$**：使う恒等式は次の通り（$\sigma_0=\sum m_a\delta_a$，$A_{ij}:=\partial_iV_0\partial_jV_0$，$P_{ij}:=\Delta^{-1}A_{ij}$）．

- $\int V^2(\partial V)^2=-\tfrac13\int V^3\Delta V=\tfrac{4\pi G}{3}\sum m_a(V^3)_a$．
- $\int\hat W(\partial V)^2=4\pi G\big[\sum m_av_a^2(V^2)_a-\tfrac16\sum m_a(V^3)_a+\sum m_a(V\hat W)_a\big]$（$(\partial V)^2=\tfrac12\Delta V^2-V\Delta V$ と $\Delta\hat W=8\pi G\sigma_{kk}-(\partial V)^2$）．
- $\hat W$ の 2 次項は $\hat W$ の場の方程式で 1 次に落ちる：$\int(-8\partial_k\hat W_{ij}\partial_k\hat W_{ij}+4\partial_k\hat W\partial_k\hat W)=\int(8\hat W_{ij}\Delta\hat W_{ij}-4\hat W\Delta\hat W)$．
- $\int r_a^{-1}F\,d^3x=-4\pi(\Delta^{-1}F)(y_a)$．これで $\int V(\partial_tV)^2$ などが $D_{ij}(b,c)=\Delta^{-1}[\partial_ir_b^{-1}\partial_jr_c^{-1}]$ の粒子位置での値になる．
- $V_2$ を含む項は，$V_2=V_2^\sigma+\tfrac12\partial_t^2X_0$（$V_2^\sigma=\sum Gm_as_a/r_a$，$s_a=\tfrac32v_a^2-(V_0)_a$，$X_0=\sum Gm_ar_a$）として
  $\tfrac12\int\sigma_2V_2^\sigma+\int\sigma_2\tfrac12\partial_t^2X_0-\frac1{16\pi G}\int\partial_t^2X_0\,\partial_t^2V_0$．最後は $\int r_a/r_b\,d^3x=-\tfrac\pi3r_{ab}^3$ で評価する．

発散する自己項（$\int r_a^{-4}d^3x$ など尺度のない積分）は次元正則化で 0 であり，2PN では Hadamard の有限部分と一致する．$\delta_a$ と場の積は，場の（粒子 $a$ 自身による特異部分を除いた）正則化値の積とする．

## 4. 粒子位置での正則化値

$U_a:=\sum_{b\ne a}\dfrac{Gm_b}{r_{ab}}$，$V_a^i:=\sum_{b\ne a}\dfrac{Gm_bv_b^i}{r_{ab}}$，$\Delta^{(a)}_{ij}(b,c):=(D_{ij}(b,c))_a$ とする．Fock 関数 $g_{bc}=\ln(r_b+r_c+r_{bc})$ による $D_{ij}(b,c)=\partial_{bi}\partial_{cj}g_{bc}$（$b\neq c$）と自己項から，$S=r_{ab}+r_{ac}+r_{bc}$ として

$$
\Delta^{(a)}_{ij}(b,c)=
\begin{cases}
-\dfrac{\delta_{ij}-n_{bc}^in_{bc}^j}{r_{bc}S}+\dfrac{(n_{bc}^i-n_{ab}^i)(n_{ac}^j+n_{bc}^j)}{S^2} & (a,b,c\ \text{相異なる})\\[2mm]
\dfrac{\delta_{ij}-n_{ab}^in_{ab}^j}{4r_{ab}^2} & (b=c\neq a)\\[2mm]
\dfrac{2n_{ao}^in_{ao}^j-\delta_{ij}}{2r_{ao}^2} & (b,c\ \text{の一方が}\ a,\ \text{他方が}\ o\neq a)\\[2mm]
0 & (b=c=a)
\end{cases}\tag{4.1}
$$

$$
(\hat W_{ij})_a=\sum_{b\neq a}\frac{Gm_b(v_b^iv_b^j-\delta_{ij}v_b^2)}{r_{ab}}-G^2\sum_{b,c}m_bm_c\Delta^{(a)}_{ij}(b,c). \tag{4.2}
$$

## 5. $N$ 体 2PN ラグランジアン

$$
L=L^{(0)}+\frac1{c^2}L^{(2)}+\frac1{c^4}L^{(4)}, \tag{5.1}
$$

$$
L^{(0)}=\sum_a\frac{m_av_a^2}2+\frac12\sum_am_aU_a,\qquad
L^{(2)}=\sum_a\frac{m_av_a^4}8+\sum_a\sum_{b\neq a}\frac{Gm_am_b}{r_{ab}}\Big[\frac32v_a^2-\frac74(v_av_b)-\frac14(n_{ab}v_a)(n_{ab}v_b)\Big]-\frac12\sum_am_aU_a^2, \tag{5.2}
$$

$$
\begin{aligned}
L^{(4)}={}&\sum_am_a\Big[\frac{v_a^6}{16}+\frac78U_av_a^4+\frac74U_a^2v_a^2+\frac14U_a^3-2(V_a\!\cdot\!v_a)v_a^2+4U_a(V_a\!\cdot\!v_a)+(\hat W_{ij})_av_a^iv_a^j-\frac12U_a(\hat W_{kk})_a\Big]\\
&+T_{V_2}+T_{\dot V}+Q+T_W^{\rm C}+T_{\rm NC},
\end{aligned}\tag{5.3}
$$

$$
\begin{aligned}
T_{V_2}&=\frac12\sum_a\sum_{b\neq a}\frac{Gm_am_bs_as_b}{r_{ab}}+\frac12\sum_am_as_a\sum_{b\neq a}Gm_b\Big[\frac{v_b^2-(n_{ab}v_b)^2}{r_{ab}}-(n_{ab}a_b)\Big]+\frac G{48}\sum_a\sum_{b\neq a}m_am_b\,\mathcal D_a\mathcal D_b\,r_{ab}^3,\\
T_{\dot V}&=G\sum_a\sum_{b\neq a}m_am_b\Big[(a_aa_b)r_{ab}-(a_av_b)(n_{ab}v_b)+(v_aa_b)(n_{ab}v_a)-\frac{(v_av_b)\big[(v_av_b)-(n_{ab}v_a)(n_{ab}v_b)\big]}{r_{ab}}\Big],\\
Q&=G^2\sum_am_a\sum_{b,c}m_bm_c\big[6v_b^iv_c^j-8v_b^jv_c^i+8(v_bv_c)\delta_{ij}+4v_a^iv_c^j\big]\Delta^{(a)}_{ij}(b,c),\\
T_W^{\rm C}&=-G^2\sum_am_a\big(v_a^iv_a^j-\delta_{ij}v_a^2\big)\sum_{b,c}m_bm_c\Delta^{(a)}_{ij}(b,c),
\end{aligned}\tag{5.4}
$$

ここで $s_a=\tfrac32v_a^2-U_a$，$\mathcal D_a=v_a^iv_a^j\partial_{ai}\partial_{aj}+a_a^i\partial_{ai}$．最後の $T_{\rm NC}$ は $h^{ij}$ の非コンパクト部分のエネルギー

$$
T_{\rm NC}:=\frac1{4\pi G}\int d^3x\,\hat W^{\rm NC}_{ij}\,\partial_iV_0\partial_jV_0=-\frac1{4\pi G}\int d^3x\,A_{ij}\,\Delta^{-1}A_{ij}
=-\frac{G^3}{4\pi}\sum_{b,c,d,f}m_bm_cm_dm_f\,\mathcal J(bc|df), \tag{5.5}
$$

$$
\mathcal J(bc|df):=\int d^3x\;\partial_ir_b^{-1}\,\partial_jr_c^{-1}\,D_{ij}(d,f). \tag{5.6}
$$

$L$ は加速度を含む（2 次まで）．運動方程式は一般化された Euler–Lagrange 方程式 $\partial L/\partial y-\frac d{dt}\partial L/\partial v+\frac{d^2}{dt^2}\partial L/\partial a=0$ から，加速度とその時間微分を低次の運動方程式で置き換えて（オーダー縮約）得る．

## 6. $T_{\rm NC}$ の評価

**2 体**：双極座標の Hadamard 有限部分積分で（[`jnc2.py`](pn2_scripts/fokker/jnc2.py)），$\mathcal J(11|22)=\mathcal J(11|12)=\mathcal J(22|12)=0$，$\mathcal J(12|12)=-4\pi/r_{12}^3$，$\mathcal J(12|21)=-2\pi/r_{12}^3$．対数項はない．よって

$$
T_{\rm NC}^{(2\text{体})}=\sum_{a<b}\frac{3G^3m_a^2m_b^2}{r_{ab}^3}. \tag{6.1}
$$

**3 体**：添字の多重集合が $\{a,a,b,c\}$ の 12 通りは，$\Delta^{-1}$ の自己随伴性から 3 種類に帰着する：

$$
T_{\rm NC}^{(3\text{体})}=-\frac{G^3}{\pi}\sum_a\sum_{\substack{b<c\\ b,c\neq a}}m_a^2m_bm_c\,\mathcal K(a;b,c),\qquad
\mathcal K(a;b,c)=\int d^3x\left\{\frac{(n_bn_c)-(n_an_b)(n_an_c)}{4r_a^2r_b^2r_c^2}+\frac{n_a^in_b^j}{r_a^2r_b^2}\big[D_{ij}(a,c)+D_{ji}(a,c)\big]\right\}. \tag{6.2}
$$

被積分関数は初等関数で，特異性は $1/r^2$ 型（積分可能），無限遠では $r^{-5}$ より速く減衰する．**絶対収束する定義積分**である．これは Chu (2009) の式 (45) の $I_{22}[a,a,b,c]$ に対応する．

3 次元数値積分（[`kint.py`](pn2_scripts/fokker/kint.py)；2 点版で厳密値 $-4\pi,-2\pi$ を 13 桁再現）で 259 個の三角形の値を求め，有理関数を当てはめたところ（[`kfit.py`](pn2_scripts/fokker/kfit.py)），$x=r_{ab}$，$y=r_{ac}$，$z=r_{bc}$ として

$$
\boxed{\;\mathcal K(a;b,c)=\frac{\pi\,N(x,y,z)}{x^3y^3z^3}\;},\qquad
\begin{aligned}
N={}&-2z^6+2(x+y)z^5+2(x^2+y^2)z^4-2(x^3+y^3)z^3-\tfrac{15}8xyz^4-xy(x+y)z^3\\
&+\tfrac34xy(x^2+y^2)z^2-x^2y^2z^2+\tfrac18xy(x^4+y^4)-\tfrac14x^3y^3
\end{aligned}\tag{6.3}
$$

が残差 $10^{-9}$（数値積分の精度）で成り立った．係数は有理数からのずれ $2\times10^{-7}$ 以下で同定した．3-4-5 三角形では $\mathcal K/\pi=-61/9000,\ -89/3000,\ -239/9000$（頂点の選び方 3 通り）で，数値積分の値と 11 桁一致する．

したがって **3 体の 2PN ラグランジアンは，調和座標ですべて初等関数表示をもつ**．(6.3) は数値的に同定したもので，解析的な証明（例えば $\Delta_{y_b}\mathcal K$ が満たす Poisson 方程式による検証）は未実施である．4 体以上では 4 点の $\mathcal J(bc|df)$ が残る．

## 7. 検証

1. **2 体**：(5.1)–(6.1) の Euler–Lagrange 方程式をオーダー縮約すると，`2pn_derivation.md` 式 (7.3) と Newton・1PN・2PN のすべてで厳密に一致（有理数演算，[`fokker2_check.py`](pn2_scripts/fokker/fokker2_check.py)，[`fokker2_cmp.py`](pn2_scripts/fokker/fokker2_cmp.py)）．作用からの導出と，測地線経由の導出が独立に一致したことになる．
2. **Chu (2009) との関係**：Chu の 2 体ラグランジアン（Phys. Rev. D 79, 044031, arXiv:0812.0012, 式 (42)）の運動方程式は，1PN まで一致し，2PN では
   $$
   L_{\rm Chu}-L=2G^2m_1m_2M\frac d{dt}\Big[\frac{(n_{12}v_{12})}{r_{12}}\Big]-\frac{2G^2m_1m_2M}{r_{12}}\,\boldsymbol n_{12}\cdot\Big(\boldsymbol a_{12}+\frac{GM}{r_{12}^2}\boldsymbol n_{12}\Big),\qquad M=m_1+m_2 \tag{7.1}
   $$
   だけ異なる（[`chu2_check.py`](pn2_scripts/chu/chu2_check.py)，[`chu2_mass.py`](pn2_scripts/chu/chu2_mass.py)）．第 1 項は全微分，第 2 項は Newton の運動方程式に比例するので，差は座標変換である．Chu のゲージ固定は線形化した de Donder 条件で，本稿の（gothic 計量に対する非線形の）調和条件と 2PN で異なるためである．
3. **Lorentz ブースト共変性**（[`boost_test.py`](pn2_scripts/fokker/boost_test.py)）：無限小ブースト $\delta\boldsymbol y_a=-\boldsymbol wt+c^{-2}(\boldsymbol w\cdot\boldsymbol y_a)\boldsymbol v_a$ に対する運動方程式の共変性の残差（$c=10,20,40,80$）：

   | | $N=2$ | $N=3$ | 比（$c$ を 2 倍） |
   |---|---|---|---|
   | Newton のみ | $3.6\times10^{-4}\to5.6\times10^{-6}$ | $2.3\times10^{-3}\to3.5\times10^{-5}$ | 4（$c^{-2}$） |
   | 1PN まで | $1.6\times10^{-5}\to3.9\times10^{-9}$ | $5.0\times10^{-4}\to1.3\times10^{-7}$ | 16（$c^{-4}$） |
   | 2PN まで | $9.8\times10^{-7}\to3.6\times10^{-12}$ | $8.5\times10^{-5}\to3.4\times10^{-10}$ | 64（$c^{-6}$） |

   3 体の速度依存項（(4.1) の第 1 行を含む項）は Lorentz 共変である．
4. **エネルギー保存**（[`energy_test.py`](pn2_scripts/fokker/energy_test.py)）：$E=\sum_a\big[\boldsymbol v_a\cdot(\partial L/\partial\boldsymbol v_a-\tfrac d{dt}\partial L/\partial\boldsymbol a_a)+\boldsymbol a_a\cdot\partial L/\partial\boldsymbol a_a\big]-L$ は，3 体の 2PN 運動方程式に沿って $c^{-6}$ の精度で保存する（$c=10,20,40$ で変動 $2.5\times10^{-3}$，$4.3\times10^{-5}$，$6.7\times10^{-7}$）．

未検証の点：3 体の静的 $G^3$ 項（$\mathcal K$ と $U_a^3$，$U_a\hat W_{kk}$ などの組）は，ブースト共変性では検査できない．導出の代数は 2 体と共通で，2 体では厳密に一致している．

## 8. 運動方程式の数値計算と最初の図

[`sims/three_body/pn3.py`](../sims/three_body/pn3.py) は，記号計算で作った (5.1) を自動微分（JAX）し，オーダー縮約した加速度 $\boldsymbol a=\boldsymbol a_{\rm N}+c^{-2}\boldsymbol a_1+c^{-4}\boldsymbol a_2$ とエネルギーを返す．2 体では式 (7.3) を機械精度で再現する．

ピタゴラス 3 体問題（$G=1$，質量 3・4・5 を 3-4-5 三角形の頂点に静止状態で置く）の $t\le10$ の軌道：[`sims/three_body/fig/pyth_t10.png`](../sims/three_body/fig/pyth_t10.png)．
