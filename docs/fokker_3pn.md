# 3PN の Fokker 作用：作用の展開と構造（第 1 部）

[`fokker_2pn.md`](fokker_2pn.md) の方法（調和ゲージの Fokker 作用）を 3PN に進める．本稿は準備の部分で，**3PN ラグランジアンそのものはまだ得ていない**．ここまでに行ったこと：

| 項目 | 状態 |
|---|---|
| 3PN に必要な場の精度の決定（§1） | 済 |
| 切り詰めた場の計量と質点ラグランジアンの $c^{-6}$ までの展開（§2） | 済 |
| 作用密度の $c^{-10}$ までの展開（§3） | 済 |
| 変分による場の方程式の再現（§4） | 済 |
| $\hat R_i$ を含む部分の還元（§5） | 済 |
| 残りの積分の分類（§6） | 済 |
| $G^1$ の部分（§7） | 済（全 PN 次数の式） |
| $G^2$ の 2 体型の部分（§8） | 済（次元正則化．試験粒子極限と Living Review 式 (339) で検証） |
| $G^2$ の 3 体項，$G^3$，$G^4$，極の除去，2 体での検証 | 未 |

記号は [`fokker_2pn.md`](fokker_2pn.md)，[`2pn_derivation.md`](2pn_derivation.md) と同じ．$h^{\alpha\beta}=\mathfrak g^{\alpha\beta}-\eta^{\alpha\beta}$，$\hat W=\hat W_{kk}$．

## 1. 必要な場の精度

Fokker 作用は場の方程式の解のまわりで停留するので，近似解 $\bar h=h-\delta h$ を代入したときの誤差は $\delta h$ の 2 次である（[`fokker_2pn.md`](fokker_2pn.md) 式 (1.2)）．重力場の作用は $\frac{c^4}{32\pi G}\int\mathcal L$ で，$\mathcal L$ の 2 次形式は $\tfrac12(h^{00}+h^{ii})^2-2(h^{0i})^2+(h^{ij})^2-(h^{ii})^2$ の形（に微分が付いたもの）である．$h^{00ii}:=h^{00}+h^{ii}$ と書くと，誤差は

$$
c^4\times\big[(\delta h^{00ii})^2,\ (\delta h^{0i})^2,\ (\delta h^{ij})^2\big]
$$

の大きさになる．3PN ラグランジアン（$c^{-6}$ まで）を得るには誤差が $\mathcal O(c^{-8})$ であればよいから，

$$
\delta h^{00ii}=\mathcal O(c^{-6}),\qquad \delta h^{0i}=\mathcal O(c^{-7}),\qquad \delta h^{ij}=\mathcal O(c^{-6}) \tag{1.1}
$$

で足りる（$h^{0i}$ は $c$ の奇数べきなので，$c^{-5}$ の項を落とすと誤差が $c^4\cdot c^{-10}=c^{-6}$ となり 3PN に効く．$c^{-7}$ からは落としてよい）．すなわち

$$
\bar h^{00}+\bar h^{ii}=-\frac{4V}{c^2}-\frac{8V^2}{c^4},\qquad
\bar h^{0i}=-\frac{4V_i}{c^3}-\frac8{c^5}\big(\hat R_i+VV_i\big),\qquad
\bar h^{ij}=-\frac4{c^4}\Big(\hat W_{ij}-\frac12\delta_{ij}\hat W\Big). \tag{1.2}
$$

2PN（[`fokker_2pn.md`](fokker_2pn.md) 式 (1.3)）との違いは $h^{0i}$ の $c^{-5}$ の項だけである．必要なポテンシャルは

- $V$：$\Box V=-4\pi G\sigma$ の 1PN 精度の解（2PN と同じ），
- $V_i$：$\Box V_i=-4\pi G\sigma_i$ の 1PN 精度の解（2PN では Newton 精度でよかった），
- $\hat W_{ij}$：$\Delta\hat W_{ij}=-4\pi G(\sigma_{ij}-\delta_{ij}\sigma_{kk})-\partial_iV\partial_jV$（2PN と同じ），
- $\hat R_i$：$\Delta\hat R_i=-4\pi G(V\sigma_i-V_i\sigma)-2\partial_kV\partial_iV_k-\frac32\partial_tV\partial_iV$（新規．[`2pn_derivation.md`](2pn_derivation.md) 式 (3.12)）．

測地線の方法で 2PN から必要だった $\hat X$ は，3PN の Fokker 作用にも現れない．$\hat R_i$ の $N$ 体での陽な式は [`2pn_derivation.md`](2pn_derivation.md) §7.1 にある：

$$
\hat R_i=\sum_a\frac{Gm_a\big[(V)_av_a^i-(V_i)_a\big]}{r_a}+G^2\sum_{a,b}m_am_b\Big(-2v_b^k+\frac32v_a^k\Big)D_{ki}(a,b),\qquad D_{ki}(a,b)=\Delta^{-1}\big[\partial_kr_a^{-1}\partial_ir_b^{-1}\big]. \tag{1.3}
$$

この次数の数え方（$n$PN の Fokker 作用に必要な計量の次数）は Bernard, Blanchet, Bohé, Faye & Marsat, *Phys. Rev. D* **93**, 084037 (2016)（[arXiv:1512.02876](https://arxiv.org/abs/1512.02876)）の「$n+2$ 法」である．

## 2. 切り詰めた場の計量と質点ラグランジアン

(1.2) から $g_{\mu\nu}=\sqrt{-\det\mathfrak g^{\cdot\cdot}}\,(\mathfrak g^{\cdot\cdot})^{-1}_{\mu\nu}$ を $1/c$ で展開する（[`matter_pn3.py`](pn3_scripts/matter_pn3.py)）：

$$
\begin{aligned}
g_{00}&=-1+\frac{2V}{c^2}-\frac{2V^2}{c^4}+\frac1{c^6}\big(-4V^3-4V\hat W+8V_kV_k\big)\\
&\quad+\frac1{c^8}\big(26V^4+16V^2\hat W-16VV_kV_k+32\hat R_kV_k+4\hat W_{kl}\hat W_{kl}-2\hat W^2\big),\\
g_{0i}&=-\frac{4V_i}{c^3}-\frac{8\hat R_i}{c^5}+\frac1{c^7}\big(16V\hat R_i+8V^2V_i+8\hat WV_i-16\hat W_{ij}V_j\big),\\
g_{ij}&=\delta_{ij}\Big(1+\frac{2V}{c^2}+\frac{2V^2}{c^4}\Big)+\frac{4\hat W_{ij}}{c^4}+\frac1{c^6}\Big[\delta_{ij}\big(-4V^3-4V\hat W+8V_kV_k\big)+8V\hat W_{ij}-16V_iV_j\Big].
\end{aligned}\tag{2.1}
$$

これは切り詰めた場 (1.2) が作る計量であって，真の計量のこの次数までの展開ではない（たとえば真の $g_{00}$ の $c^{-6}$ には $\hat X$ が入る）．Fokker 作用に代入するのは (2.1) でよい．

質点のラグランジアン $L_a=-m_ac^2\sqrt{-g_{\mu\nu}v_a^\mu v_a^\nu/c^2}$（ポテンシャルは粒子 $a$ の位置での値）：

$$
\begin{aligned}
\frac{L_a}{m_a}=&-c^2+\frac{v^2}2+V+\frac1{c^2}\Big(\frac{v^4}8+\frac32Vv^2-\frac12V^2-4V_iv^i\Big)\\
&+\frac1{c^4}\Big(\frac{v^6}{16}+\frac78Vv^4+\frac94V^2v^2-\frac52V^3-2V\hat W-2(V_iv^i)v^2-4VV_iv^i+4V_iV_i+2\hat W_{ij}v^iv^j-8\hat R_iv^i\Big)\\
&+\frac1{c^6}\Big(\frac5{128}v^8+\frac{11}{16}Vv^6+\frac{49}{16}V^2v^4-\frac74V^3v^2+\frac{85}8V^4
-\frac32(V_iv^i)v^4-10V(V_iv^i)v^2+6V^2(V_iv^i)\\
&\qquad+6V_iV_iv^2-4VV_iV_i+\hat W_{ij}v^iv^jv^2+6V\hat W_{ij}v^iv^j-3V\hat Wv^2+6V^2\hat W+8\hat W(V_iv^i)-16\hat W_{ij}V_iv^j\\
&\qquad+2\hat W_{ij}\hat W_{ij}-\hat W^2-4(\hat R_iv^i)v^2+8V(\hat R_iv^i)+16\hat R_iV_i\Big).
\end{aligned}\tag{2.2}
$$

$c^{-4}$ の行が [`fokker_2pn.md`](fokker_2pn.md) 式 (2.2) と $-8VV_iv^i-8\hat R_iv^i$ だけ違うのは，$\bar h^{0i}$ に $c^{-5}$ の項を加えたためである．

## 3. 作用密度の展開

(1.2) を [`fokker_2pn.md`](fokker_2pn.md) 式 (1.1) に代入し，$\mathcal L=\sum_nc^{-n}\mathcal L_n$ と展開する（[`action_pn3.py`](pn3_scripts/action_pn3.py)）．成分で得た多項式（$\mathcal L_{10}$ は 466 項）を，回転不変な縮約の線形結合に書き直す（[`invariants.py`](pn3_scripts/invariants.py)：重みと微分の数が合う完全縮約をすべて生成し，係数を解いて厳密に一致することを確認）．以下は部分積分をしていない，恒等的に成り立つ式である．

$$
\mathcal L_4=-4\,\partial_iV\partial_iV,\qquad
\mathcal L_6=4(\partial_tV)^2+32\,\partial_tV\partial_iV_i-32\,\partial_iV\partial_tV_i+16(\partial_iV_i)^2+16\,\partial_jV_i\partial_jV_i-16\,\partial_jV_i\partial_iV_j, \tag{3.1}
$$

$$
\begin{aligned}
\mathcal L_8=\ &+16V\,\partial_t V\partial_t V +32V_{i}\,\partial_t V\partial_i V +64V\,\partial_t V\partial_i V_{i} +64\partial_t V\partial_i \hat R_{i}\\
&+8\hat W_{jj}\,\partial_i V\partial_i V +16\hat W_{ij}\,\partial_i V\partial_j V +64V^2\,\partial_i V\partial_i V -64V\,\partial_i V\partial_t V_{i}\\
&-64V_{j}\,\partial_i V\partial_j V_{i} +64V_{i}\,\partial_i V\partial_j V_{j} -64\partial_i V\partial_t \hat R_{i} +16V\,\partial_i V\partial_i \hat W_{jj}\\
&-16\partial_t V_{i}\partial_t V_{i} -32\partial_t V_{i}\partial_j \hat W_{ij} +64\partial_i V_{i}\partial_j \hat R_{j} +64\partial_j V_{i}\partial_j \hat R_{i}\\
&-64\partial_j V_{i}\partial_i \hat R_{j} +32\partial_j V_{i}\partial_t \hat W_{ij} +4\partial_j \hat W_{ii}\partial_j \hat W_{kk} -16\partial_i \hat W_{ij}\partial_k \hat W_{jk}\\
&-8\partial_k \hat W_{ij}\partial_k \hat W_{ij} +16\partial_k \hat W_{ij}\partial_j \hat W_{ik}
\end{aligned}\tag{3.2}
$$

$$
\begin{aligned}
\mathcal L_{10}=\ &-8\hat W_{ii}\,\partial_t V\partial_t V -32V^2\,\partial_t V\partial_t V +64\hat R_{i}\,\partial_t V\partial_i V +64VV_{i}\,\partial_t V\partial_i V\\
&-64\hat W_{jj}\,\partial_t V\partial_i V_{i} -256V^2\,\partial_t V\partial_i V_{i} -16V\,\partial_t V\partial_t \hat W_{ii} -64V_{j}\,\partial_t V\partial_j \hat W_{ii}\\
&+64V_{j}\,\partial_t V\partial_i \hat W_{ij} +64V_{j}V_{j}\,\partial_i V\partial_i V -64V\hat W_{jj}\,\partial_i V\partial_i V -256V^3\,\partial_i V\partial_i V\\
&+64\hat W_{jj}\,\partial_i V\partial_t V_{i} +256V^2\,\partial_i V\partial_t V_{i} -128\hat R_{j}\,\partial_i V\partial_i V_{j} +128VV_{j}\,\partial_i V\partial_j V_{i}\\
&-128VV_{j}\,\partial_i V\partial_i V_{j} -128VV_{i}\,\partial_i V\partial_j V_{j} -128V_{j}\,\partial_i V\partial_j \hat R_{i} +128V_{i}\,\partial_i V\partial_j \hat R_{j}\\
&-64V_{j}\,\partial_i V\partial_t \hat W_{ij} +64V_{i}\,\partial_i V\partial_t \hat W_{jj} +16\hat W_{kk}\,\partial_i V\partial_i \hat W_{jj} -32\hat W_{jk}\,\partial_i V\partial_i \hat W_{jk}\\
&-32V^2\,\partial_i V\partial_i \hat W_{jj} -64V\,\partial_t V_{i}\partial_t V_{i} -128V_{j}\,\partial_t V_{i}\partial_j V_{i} -128V_{j}\,\partial_t V_{i}\partial_i V_{j}\\
&+128V_{i}\,\partial_t V_{i}\partial_j V_{j} -64\partial_t V_{i}\partial_t \hat R_{i} -64V\,\partial_t V_{i}\partial_j \hat W_{ij} +64V\,\partial_t V_{i}\partial_i \hat W_{jj}\\
&-32\hat W_{kk}\,\partial_i V_{i}\partial_j V_{j} -32\hat W_{kk}\,\partial_j V_{i}\partial_j V_{i} -64\hat W_{jk}\,\partial_j V_{i}\partial_k V_{i} +32\hat W_{kk}\,\partial_j V_{i}\partial_i V_{j}\\
&+64\hat W_{ik}\,\partial_j V_{i}\partial_j V_{k} -64V^2\,\partial_i V_{i}\partial_j V_{j} -64V^2\,\partial_j V_{i}\partial_j V_{i} +64V^2\,\partial_j V_{i}\partial_i V_{j}\\
&-128V\,\partial_i V_{i}\partial_j \hat R_{j} -128V\,\partial_j V_{i}\partial_j \hat R_{i} +128V\,\partial_j V_{i}\partial_i \hat R_{j} -64V\,\partial_i V_{i}\partial_t \hat W_{jj}\\
&+64V\,\partial_j V_{i}\partial_t \hat W_{ij} -64V_{k}\,\partial_i V_{i}\partial_k \hat W_{jj} +128V_{k}\,\partial_i V_{i}\partial_j \hat W_{jk} +128V_{k}\,\partial_j V_{i}\partial_j \hat W_{ik}\\
&-128V_{k}\,\partial_j V_{i}\partial_i \hat W_{jk} +64V_{j}\,\partial_j V_{i}\partial_i \hat W_{kk} -64V_{i}\,\partial_j V_{i}\partial_j \hat W_{kk} -64\partial_t \hat R_{i}\partial_j \hat W_{ij}\\
&+64\partial_i \hat R_{i}\partial_j \hat R_{j} +64\partial_j \hat R_{i}\partial_j \hat R_{i} -64\partial_j \hat R_{i}\partial_i \hat R_{j} +64\partial_j \hat R_{i}\partial_t \hat W_{ij}\\
&-4\partial_t \hat W_{ii}\partial_t \hat W_{jj} +8\partial_t \hat W_{ij}\partial_t \hat W_{ij}
\end{aligned}\tag{3.3}
$$

（$\mathcal L_8$ が [`fokker_2pn.md`](fokker_2pn.md) 式 (2.1) と見かけ上違うのは，$\bar h^{0i}$ の $c^{-5}$ の項を加えたことと，部分積分をしていないことによる．）

3PN ラグランジアンは $L^{(6)}=\frac1{32\pi G}\int d^3x\,\mathcal L_{10}+\sum_a(L_a)_{c^{-6}}$ に，低次の項から繰り上がる部分（$V$，$V_i$ の 1PN 部分，$\sigma$ の PN 補正）を加えたものである．

## 4. 確認：変分で場の方程式が出る

$V_i$ と $\hat R_i$ は $\bar h^{0i}=-4c^{-3}[V_i+2c^{-2}(\hat R_i+VV_i)]$ を通してだけ入る．作用を $V_i$ で変分した式の相対次数 $c^{-2}$ の部分は，$\Box V_i=-4\pi G\sigma_i$（$\sigma_i=\sum_am_av_a^i\delta_a[1+(\frac12v_a^2-V)/c^2]$）のもとで

$$
E_{V_i}[\mathcal L_8]=32\,\partial_t^2V_i-64V\Delta V_i+64V_i\Delta V \tag{4.1}
$$

でなければならない（$E_\phi[\mathcal L]=\partial\mathcal L/\partial\phi-\partial_\mu(\partial\mathcal L/\partial(\partial_\mu\phi))$）．導出：$E_{V_i}[\mathcal L_6]=-32\Delta V_i$ なので，全体の変分は

$$
\frac1{32\pi G}\Big(-32\Delta V_i+\frac1{c^2}E_{V_i}[\mathcal L_8]\Big)+\sum_am_a\delta_a\Big[-4v^i+\frac1{c^2}\big(-4Vv^i+8V_i-2v^2v^i\big)\Big]=0 .
$$

第 1 項に $\Delta V_i=c^{-2}\partial_t^2V_i-4\pi G\sigma_i$ を入れると $\delta_a$ の $c^0$ の項は消え，$c^{-2}$ の $\delta_a$ の項は $4v^i(\frac12v^2-V)-4Vv^i+8V_i-2v^2v^i=-8Vv^i+8V_i$ となる．$\sum m_av_a^i\delta_a=-\Delta V_i/4\pi G$，$\sum m_a\delta_a=-\Delta V/4\pi G$（最低次）を使って (4.1) を得る．

(3.2) から計算した $E_{V_i}[\mathcal L_8]$ は $-64\Delta\hat R_i$ を含む．これに $\hat R_i$ の方程式（§1）と最低次の調和条件 $\partial_tV+\partial_kV_k=0$ を代入すると，(4.1) との差が恒等的に 0 になる（[`fieldeq_check.py`](pn3_scripts/fieldeq_check.py)，3 成分とも）．これは (1.2) の $\hat R_i$ の係数と [`2pn_derivation.md`](2pn_derivation.md) 式 (3.12) の整合性の確認になっている．同じスクリプトで恒等式

$$
E_{\hat R_i}[\mathcal L_8]=2E_{V_i}[\mathcal L_6]=-64\Delta V_i,\qquad E_{\hat R_i}[\mathcal L_{10}]=2E_{V_i}[\mathcal L_8]-4VE_{V_i}[\mathcal L_6] \tag{4.2}
$$

も確認した．

## 5. $\hat R_i$ を含む部分の還元

作用の中で $\hat R_i$ に依存する部分を，$\hat R_i$ の次数で分ける．

**$c^{-4}$（2PN の次数）**：$\frac1{32\pi G}\int(\mathcal L_8\text{ の }\hat R\text{ 1 次の項})-8\sum_am_av_a^i(\hat R_i)_a=-\frac2{\pi G}\int\hat R_i\Delta V_i-8\int\hat R_i\sigma_i^{(0)}$（部分積分と (4.2)）．$\Delta V_i=-4\pi G\sigma_i^{(0)}+\mathcal O(c^{-2})$ なので $c^{-4}$ では消える．これが 2PN で $\hat R_i$ が不要だった理由である．

**$c^{-6}$（3PN）**：$\hat R_i$ の 2 次の項は (3.3) の最後の方の $64(\partial_i\hat R_i)^2+64\partial_j\hat R_i\partial_j\hat R_i-64\partial_j\hat R_i\partial_i\hat R_j$ だけで，部分積分すると $-64\hat R_i\Delta\hat R_i$．$\hat R_i$ の 1 次の項（上の $c^{-4}$ の項の残り，(3.3) と (2.2) の 1 次の項）をまとめて $\int\hat R_iJ_i$ と書くと

$$
S_{\hat R}=\frac1{c^6}\int dt\Big[-\frac2{\pi G}\int d^3x\,\hat R_i\Delta\hat R_i+\int d^3x\,\hat R_iJ_i\Big].
$$

$\hat R_i$ についての停留条件は $-\frac4{\pi G}\Delta\hat R_i+J_i=0$ で，これは §4 で確認した $\hat R_i$ の方程式そのものである．よって解の上で $J_i=\frac4{\pi G}\Delta\hat R_i$ となり，

$$
L_{\hat R}=\frac2{\pi Gc^6}\int d^3x\,\hat R_i\Delta\hat R_i=-\frac2{\pi Gc^6}\int d^3x\,\partial_j\hat R_i\partial_j\hat R_i . \tag{5.1}
$$

$J_i$ の中身を個別に計算する必要はない．$\Delta\hat R_i$ に §1 の方程式を入れ，$\hat R_i=\hat R_i^{\rm C}+\hat R_i^{\rm NC}$（(1.3) の第 1 項と第 2 項）と分けると

$$
L_{\hat R}=\frac1{c^6}\Big\{-8\sum_am_a\Big[\big(Vv^i-V_i\big)\hat R_i\Big]_a+\frac2{\pi G}\int d^3x\,\hat R_i^{\rm C}N_i+\frac2{\pi G}\int d^3x\,\hat R_i^{\rm NC}N_i\Big\},\qquad N_i=-2\partial_kV\partial_iV_k-\frac32\partial_tV\partial_iV . \tag{5.2}
$$

- 第 1 項：粒子位置での値（$G^3v^2$ と $G^4v^2$）．
- 第 2 項：$\int r_a^{-1}N_i\,d^3x=-4\pi(\Delta^{-1}N_i)(\boldsymbol y_a)=-4\pi(\hat R_i^{\rm NC})_a$ なので，これも粒子位置での値．
- 第 3 項：$-\frac2{\pi G}\int(\partial_j\hat R_i^{\rm NC})^2$．$G^4v^2$ の 4 点積分で，$\int D_{ki}(a,b)\,\partial_lr_c^{-1}\partial_ir_d^{-1}d^3x$ の形．2 体では Fock 関数 $g=\ln(r_1+r_2+r_{12})$ の微分と $r_1,r_2$ のべきの積の全空間積分になる．

## 6. 残りの積分の分類

$L^{(6)}$ に現れる積分を $G$ のべきで分ける（$v^{2k}G^n$，$k+n=4$）．

| 型 | 例 | 評価の手段 | 3 体での見通し |
|---|---|---|---|
| コンパクト（粒子位置の値） | $\sum m_a(V^4)_a$，$\sum m_a(\hat W_{ij}\hat W_{ij})_a$，(5.2) 第 1 項 | 正則化した値の代入 | 2PN で使った値で足りるが，積の正則化が問題になる（下記） |
| 2 点積分 | $V$，$V_i$ の時間微分の展開から出る $\int r_a^\alpha r_b^\beta d^3x$ | Riesz の公式（下記） | 対ごとの和．そのまま使える |
| 3 点積分（$G^3$） | $\int\hat W_{ij}\partial_tV_i\partial_jV$，$\int V(\partial_tV_i)^2$，$V$ の 1PN 部分を含む $\int\partial_t^2X\,\partial V\partial V$ 型 | $D_{ij}(b,c)$ とその時間微分，および $\Delta^{-1}(r_b\,\partial\partial r_c^{-1})$ 型の関数 | 2PN と同じく 3 辺の関数になる見込み．要確認 |
| 4 点積分（$G^4$） | (5.2) 第 3 項，$\int V\hat W^{\rm NC}_{ij}\partial_iV\partial_jV$，$\int\hat W^{\rm NC}\hat W^{\rm NC}$ 型 | 2 体：双極座標での有限部分積分（[`pf_bipolar.py`](pn2_scripts/pf_bipolar.py)）．$\pi^2$ を含む係数が出るはず | 3 体・4 体・5 体の項が現れる．定義積分として残す可能性が高い |

Riesz の公式（解析接続で定義）：

$$
\int d^3x\,r_a^\alpha r_b^\beta=\pi^{3/2}\frac{\Gamma\big(\frac{\alpha+3}2\big)\Gamma\big(\frac{\beta+3}2\big)\Gamma\big(-\frac{\alpha+\beta+3}2\big)}{\Gamma\big(-\frac\alpha2\big)\Gamma\big(-\frac\beta2\big)\Gamma\big(\frac{\alpha+\beta+6}2\big)}\,r_{ab}^{\alpha+\beta+3}.
$$

（$\alpha=\beta=-1$ で $-2\pi r_{ab}$，$\alpha=1,\beta=-1$ で $-\frac\pi3r_{ab}^3$．2PN で使った値を再現する．）

**正則化**．2PN までは Hadamard の有限部分と次元正則化が一致したが，3PN では一致しない．文献の経緯：

- Blanchet & Faye, *Phys. Rev. D* **63**, 062005 (2001)（[arXiv:gr-qc/0007051](https://arxiv.org/abs/gr-qc/0007051)）：調和座標の 3PN 運動方程式を Hadamard 正則化で導出．未定定数が 1 つ（$\lambda$）残る．ほかに座標変換で動かせる定数 $r_1',r_2'$ が $\ln(r_{12}/r_a')$ の形で入る．
- Blanchet, Damour & Esposito-Farèse, *Phys. Rev. D* **69**, 124007 (2004)（[arXiv:gr-qc/0311052](https://arxiv.org/abs/gr-qc/0311052)）：次元正則化で $\lambda=-1987/3080$ と確定．
- Itoh & Futamase, *Phys. Rev. D* **68**, 121501 (2003)（[arXiv:gr-qc/0310028](https://arxiv.org/abs/gr-qc/0310028)）：正則化の曖昧さのない別の方法で同じ結果．

Blanchet の Living Review（[arXiv:1310.1528](https://arxiv.org/abs/1310.1528)v6）§3.1.2 に，調和座標では 3PN から $1/\varepsilon$ の極が現れること（脚注 61），極は世界線のずらしで吸収できること（Theorem 11）がまとめられている．同 §3.2.1 の式 (322) が $d$ 次元の作用（本稿 §8.3 で使う $\frac1{d-1}$ の係数），式 (333) が $n+2$ 法の成分の取り方である．上の 3 論文そのものは原文を確認していない．

原因は，粒子位置での積の値が Hadamard 正則化では分配的でない（$(FG)_a\neq(F)_a(G)_a$）ことにある．たとえば $\hat W_{ij}$ は粒子 $a$ の近くで自己項 $\propto G^2m_a^2\,\partial_{ij}\ln r_a$ をもち，これと他の因子の展開の積が $r_a\to0$ で方向に依存する有限値を残す．$d$ 次元ではこの項は $r_a^{-2(d-3)}$ の因子を伴い解析接続で 0 になるが，3 次元の有限部分は角度平均を拾う．

3 体以上の 3PN 相互作用は，私の知る限り，すべての項が初等関数で与えられた形では文献にない．2PN の 3 体項（[`fokker_2pn.md`](fokker_2pn.md) §6）より難しく，定義積分のまま残る項が出ることを想定している．

## 7. $G$ の 1 次の部分：時間対称な Green 関数による作用

$L^{(6)}$ のうち $G$ の 1 次の項（$v^6\,Gm_am_b/r$ の次数）は，§3 の還元を経ずに決まる．

Fokker 作用の $G^1$ の部分は，線形化した場の方程式 $\Box h^{\mu\nu}=\frac{16\pi G}{c^4}T^{\mu\nu}$ の解を 2 次の作用に代入したもので，2 つの世界線の間の相互作用

$$
S_{ab}=Gm_am_b\int\!\!\int dt_a\,dt_b\;W_{ab}\;\mathcal G\big(t_a-t_b,\ r\big),\qquad r=|\boldsymbol y_a(t_a)-\boldsymbol y_b(t_b)|, \tag{7.1}
$$

$$
W_{ab}=2\gamma_a\gamma_b\Big(1-\frac{\boldsymbol v_a\cdot\boldsymbol v_b}{c^2}\Big)^2-\frac1{\gamma_a\gamma_b},\qquad
\mathcal G(\tau,r)=\frac{\delta(\tau-r/c)+\delta(\tau+r/c)}{2r}
$$

になる（$\gamma_a=(1-v_a^2/c^2)^{-1/2}$，$\boldsymbol v_a=\boldsymbol v_a(t_a)$）．$W_{ab}$ の由来：質点の $T^{\mu\nu}=m\int d\tau\,u^\mu u^\nu\delta^4$ どうしを $\eta_{\mu\alpha}\eta_{\nu\beta}-\frac12\eta_{\mu\nu}\eta_{\alpha\beta}$ で縮約すると $(u_a\cdot u_b)^2-\frac12c^4$ に比例し，$u_a\cdot u_b=-\gamma_a\gamma_b(c^2-\boldsymbol v_a\cdot\boldsymbol v_b)$，$d\tau=dt/\gamma$ から $[2\gamma_a^2\gamma_b^2(1-\boldsymbol v_a\cdot\boldsymbol v_b/c^2)^2-1]/(\gamma_a\gamma_b)$．規格化は静的極限 $\int dt_b\,\mathcal G=1/r$ で Newton のポテンシャルに合わせる．Green 関数が遅延と先進の平均なのは，Fokker 作用が保存的な部分を与えるからである．(7.1) は Lorentz 不変である．

**PN 展開**．$\delta(\tau\mp r/c)$ を $r/c$ で Taylor 展開すると奇数次が相殺して

$$
\mathcal G(\tau,r)=\sum_{k\ge0}\frac{r^{2k-1}}{(2k)!\,c^{2k}}\,\delta^{(2k)}(\tau).
$$

$\delta^{(2k)}(t_a-t_b)=\partial_{t_a}^k(-\partial_{t_b})^k\delta(t_a-t_b)$ と書いて部分積分すると（$t_a$ で $k$ 回，$t_b$ で $k$ 回，符号は $(-1)^k\cdot(-1)^k\cdot(-1)^k$）

$$
L_{ab}=Gm_am_b\sum_{k\ge0}\frac{(-1)^k}{(2k)!\,c^{2k}}\Big[\partial_{t_a}^k\partial_{t_b}^k\big(W_{ab}\,r^{2k-1}\big)\Big]_{t_a=t_b=t}. \tag{7.2}
$$

$W_{ab}=\sum_jc^{-2j}W_j$ の係数は，$p=v_a^2$，$q=v_b^2$，$s=\boldsymbol v_a\cdot\boldsymbol v_b$ として

$$
W_0=1,\quad W_1=\frac32(p+q)-4s,\quad W_2=\frac78(p^2+q^2)+\frac14pq-2s(p+q)+2s^2,
$$

$$
W_3=\frac{11}{16}(p^3+q^3)+\frac5{16}pq(p+q)-\frac s2(3p^2+2pq+3q^2)+s^2(p+q).
$$

（$\frac32,\frac78,\frac{11}{16}$ は (2.2) の $Vv^2,Vv^4,Vv^6$ の係数と一致する．）$n$PN の $G^1$ の部分は (7.2) の $c^{-2n}$ の係数

$$
L^{(2n)}_{ab}\big|_{G^1}=Gm_am_b\sum_{k=0}^n\frac{(-1)^k}{(2k)!}\Big[\partial_{t_a}^k\partial_{t_b}^k\big(W_{n-k}\,r^{2k-1}\big)\Big]_{t_a=t_b=t} \tag{7.3}
$$

である．時間微分は $\boldsymbol y_a(t_a)$ と $\boldsymbol v_a(t_a)$ に作用するので，$L^{(2n)}$ は位置の $n$ 階微分までを含む（3PN では加速度の時間微分 $\dot{\boldsymbol a}$ まで）．

**確認**（[`pm1.py`](pn3_scripts/pm1.py)）：

- $n=1$：$k=0$ の $W_1/r$ と $k=1$ の $-\frac12\partial_{t_a}\partial_{t_b}r=\frac1{2r}[(v_av_b)-(n_{ab}v_a)(n_{ab}v_b)]$ を足すと $\frac{Gm_am_b}{r}[\frac32(v_a^2+v_b^2)-\frac72(v_av_b)-\frac12(n_{ab}v_a)(n_{ab}v_b)]$．EIH ラグランジアンの $G^1$ の項に一致する（記号計算で差が 0）．
- $n=2$：(7.3) と，[`fokker_2pn.md`](fokker_2pn.md) 式 (5.3)–(5.4) の $G^1$ の部分とは全微分だけ違いうる．両者の一般化された Euler–Lagrange 式 $\partial_yL-\frac d{dt}\partial_vL+\frac{d^2}{dt^2}\partial_aL$ を，任意の $(y,v,a,\dot a,\ddot a)$ で比べると差は $3\times10^{-14}$（大きさ $10^2$）．§3 の還元とは独立な方法で，2PN ラグランジアンの $G^1$ の部分が確かめられた．

3PN の $G^1$ の部分は (7.3) で $n=3$ としたもので確定する．残るのは $G^2v^4$，$G^3v^2$，$G^4$ の部分である．

## 8. $G$ の 2 次の部分

### 8.1 構成

作用を場のべきで $S=-\frac12hKh+J_1h+\frac12J_2hh+V_3(h)+\cdots$ と書く（$K$：波動演算子，$J_n$：質点との $n$ 次の結合，$V_3$：場の 3 次の自己相互作用）．解を $h=h_1+h_2+\cdots$（$Kh_1=J_1$）と展開して代入すると，$G^2$ の次数では $h_2$ の項が $(-h_1K+J_1)h_2=0$ で落ち，

$$
S_F\big|_{G^2}=V_3(h_1)+\frac12J_2h_1h_1 \tag{8.1}
$$

となる．すなわち「線形場 3 本の 3 点頂点」と「質点ラグランジアンの場について 2 次の部分」である．線形場は厳密にわかっていて，

$$
h_1^{\mu\nu}=\sum_bh_b^{\mu\nu},\qquad h_b^{\mu\nu}=-\frac{4Gm_b}{c^4}\sum_{k\ge0}\frac1{(2k)!\,c^{2k}}\,\partial_t^{2k}\big[\gamma_bv_b^\mu v_b^\nu\,r_b^{2k-1}\big],\qquad v_b^\mu=(c,\boldsymbol v_b). \tag{8.2}
$$

§1 の切り詰めた場ではなく (8.2) を必要な次数まで使う（(8.1) は $h_1$ の誤差について 1 次なので，$n+2$ 法の数え方は使えない）．

- 3 点頂点：[`fokker_2pn.md`](fokker_2pn.md) 式 (1.1) を一般の $h^{\mu\nu}$ について 3 次まで展開する（$c^{-10}$ までで 256 項）．
- 2 体型の項 $G^2m_a^2m_b$ は「頂点の 2 本が粒子 $a$，1 本が $b$」と「$b$ の位置での $h_ah_a$」の和．3 本とも同じ粒子の項は尺度のない積分で 0．
- 積分：$a$ の 2 本の積は $\rho_a^Mr_a^\gamma$（$\boldsymbol\rho_a=\boldsymbol x-\boldsymbol y_a$，$M$ は多重指数）の和，$b$ の 1 本は $\partial_{y_b}^Nr_b^s$ の和に書けるので，必要なのは

$$
I^M(\gamma,s)=\int d^3x\,\rho_a^M\,r_a^\gamma\,r_b^s,\qquad
I^{M}(\gamma,s)=\frac1{\gamma+2}\Big[\partial_{y_b^i}I^{M-e_i}(\gamma+2,s)-(M_i-1)\,I^{M-2e_i}(\gamma+2,s)\Big] \tag{8.3}
$$

  と Riesz の公式（§6）だけである．漸化式は $\rho^ir^\gamma=\partial_i r^{\gamma+2}/(\gamma+2)$ と部分積分から出る．

実装は [`g2.py`](pn3_scripts/g2.py)（3 次元）と [`g2d.py`](pn3_scripts/g2d.py)（次元正則化）．

### 8.2 1PN，2PN の再現

| 次数 | 結果 |
|---|---|
| 1PN | $G^2m_a^2m_b$ の係数は $-1/(2r_{ab}^2)$．$-\frac12\sum m_aU_a^2$ に一致 |
| 2PN | [`fokker_2pn.md`](fokker_2pn.md) 式 (5.3)–(5.4) の $G^2$ の 2 体部分と，一般化された Euler–Lagrange 式が任意の $(y,v,a,\dot a,\ddot a)$ で一致（差 $1\times10^{-14}$，大きさ 7．[`g2_check.py`](pn3_scripts/g2_check.py)） |

2PN の $G^2$ の部分は，[`fokker_2pn.md`](fokker_2pn.md) の還元（場の方程式を使って粒子位置の値に落とす方法）とはまったく別の経路で確かめられたことになる．

### 8.3 3PN：極と次元正則化

3 次元で (8.3) を解析接続（$r_a^\gamma\to r_a^{\gamma+\eta}$）で計算すると，3PN で $1/\eta$ の極が残る．原因は無限遠での対数発散である．(8.2) の $k\ge1$ の項は遠方で増大し（$\partial_t^4r^3\sim r^2$），PN 展開した被積分関数が $r^{-3}$ で落ちる項をもつ．極がある場合，有限部分は正則化の方法に依存するので，$d=3+\varepsilon$ 次元で計算し直した．3 次元との違いは次の通り．

- ポテンシャル：$r_b^{2k-1}/(2k)!\to\tilde k\,c_k\,r_b^{2k-1-\varepsilon}$，$\tilde k=\Gamma(\frac{d-2}2)/\pi^{\frac{d-2}2}$，$c_k=\prod_{j=1}^k[2j(2j-1-\varepsilon)]^{-1}$（$\Delta r^\lambda=\lambda(\lambda+d-2)r^{\lambda-2}$ から）．
- Riesz の公式：$\int d^dx\,r_a^\alpha r_b^\beta=\pi^{d/2}\dfrac{\Gamma(\frac{\alpha+d}2)\Gamma(\frac{\beta+d}2)\Gamma(-\frac{\alpha+\beta+d}2)}{\Gamma(-\frac\alpha2)\Gamma(-\frac\beta2)\Gamma(\frac{\alpha+\beta+2d}2)}\,r_{ab}^{\alpha+\beta+d}$．
- 作用密度：(1.1) の $\frac12\mathfrak g_{\alpha\beta}\mathfrak g_{\mu\nu}$ の係数 $\frac12$ が $\frac1{d-1}$ になる．微分の添字どうしの縮約 $\partial_i\cdot\partial_i$ は余分な $d-3$ 次元にも走る（外から与えるベクトルは 3 次元部分空間に置き，余分な方向を代表する成分を 1 つ加えて重み $\varepsilon$ を付ける）．

1PN，2PN では極がなく，$d$ 次元の結果の $\varepsilon\to0$ は 3 次元の結果と厳密に一致する（回帰確認）．

**結果**．$\ell_0$ を $G=G_{\rm N}\ell_0^{\varepsilon}$ で入る長さ，$\bar q=4\pi e^{\gamma_{\rm E}}$ として

$$
L^{(6)}\big|_{G^2,\ 2\text{ 体型}}=\sum_{a\neq b}G_{\rm N}^2m_a^2m_b\Big\{F_{ab}+R_{ab}\Big[\frac1\varepsilon-2\ln\frac{r_{ab}\,\bar q^{1/2}}{\ell_0}\Big]\Big\}, \tag{8.4}
$$

$$
\begin{aligned}
R_{ab}=\ &\frac{13}3(\boldsymbol v_a\cdot\dot{\boldsymbol a}_a)+\frac53(\boldsymbol v_a\cdot\dot{\boldsymbol a}_b)+\frac53(\dot{\boldsymbol a}_a\cdot\boldsymbol v_b)+\frac43(\boldsymbol v_b\cdot\dot{\boldsymbol a}_b)
-\frac13a_a^2-2(\boldsymbol a_a\cdot\boldsymbol a_b)+\frac13a_b^2+(\ddot{\boldsymbol a}_a-\ddot{\boldsymbol a}_b)\cdot(\boldsymbol y_a-\boldsymbol y_b)\\
\simeq\ &-\frac{11}3\big(a_a^2+2\,\boldsymbol a_a\cdot\boldsymbol a_b\big)\quad(\text{全微分を除いて}).
\end{aligned}\tag{8.5}
$$

- $\tilde k^2$ を括り出すと，$\gamma_{\rm E}$，$\ln\pi$，$\ln2$ はすべて $\bar q$ にまとまり，$F_{ab}$ は有理係数だけになる．
- $F_{ab}$ は成分表示で 1689 項，位置の 4 階微分 $\ddot{\boldsymbol a}$ までを含む．[`g2_pair_data.py`](pn3_scripts/g2_pair_data.py) に収めた（回転不変な形への整理はまだ）．
- 3 次元の解析接続で得た有限部分との差は，全微分を除いて $\frac{163}{18}a_a^2+\frac{209}{18}\boldsymbol a_a\cdot\boldsymbol a_b$ で，(8.5) に比例しない．3 次元の計算では 3PN は正しく求まらない．

**極の構造**．(8.5) を 2 つの順序で足すと

$$
\sum_{a\neq b}G^2m_a^2m_bR_{ab}\simeq-\frac{11}3G^2\Big[M\Big(\sum_am_a\boldsymbol a_a\Big)^2-\sum_am_a^3a_a^2\Big],\qquad M=\sum_am_a .
$$

第 1 項は $\sum m_a\boldsymbol a_a$（Newton の運動方程式で 0）の 2 次なので，$1/\varepsilon$ の係数としては 3PN の運動方程式に効かない（対数の項は別で，§8.5）．第 2 項は世界線のずらし $\boldsymbol y_a\to\boldsymbol y_a+\boldsymbol\xi_a$，$\boldsymbol\xi_a\propto\frac{11}3\frac{G^2m_a^2}{c^6}\frac1\varepsilon\boldsymbol a_a$ で吸収できる形である（$\delta L=\sum_a(\delta L/\delta\boldsymbol y_a)\cdot\boldsymbol\xi_a$，$\delta L/\delta\boldsymbol y_a=-m_a(\boldsymbol a_a-\boldsymbol a_a^{\rm N})+\cdots$）．係数 $\frac{11}3$ と組み合わせ $\frac1\varepsilon-2\ln(r\bar q^{1/2}/\ell_0)$ は，Blanchet, Damour & Esposito-Farèse (2004) が次元正則化の 3PN 運動方程式から極を除くのに使ったずらしと同じ形である（記憶に基づく照合）．ずらしは $G^3$ の極 $\frac{11}{3\varepsilon}G^2\sum m_a^3\boldsymbol a_a\cdot\boldsymbol a_a^{\rm N}$ も生むので，極が最終的に消えることの確認は $G^3$ の部分が揃ってからになる．

### 8.4 検証：試験粒子極限

$G^2m_a^2m_b$ の項は，$m_b\to0$ で「質量 $m_a$ の物体の場の中の試験粒子 $b$」のラグランジアンの $G^2$ の部分になる．$a$ が等速運動（速度 $\boldsymbol V$）のとき，これは調和座標の Schwarzschild 計量

$$
ds^2=-\frac{R-\mathcal M}{R+\mathcal M}c^2dT^2+\frac{R+\mathcal M}{R-\mathcal M}dR^2+(R+\mathcal M)^2d\Omega^2,\qquad\mathcal M=\frac{Gm_a}{c^2}
$$

を速度 $\boldsymbol V$ で Lorentz 変換したものの測地線である．(8.4) の $\{\cdots\}$ と測地線ラグランジアンの $\mathcal M^2$ の部分について，粒子 $b$ の Euler–Lagrange 式を乱数の配位で比べた（[`g2_testmass.py`](pn3_scripts/g2_testmass.py)）：

| 次数 | $a$ が静止 | $a$ が等速運動 |
|---|---|---|
| 1PN | $1.5\times10^{-16}$（大きさ $2\times10^{-2}$） | $2.4\times10^{-15}$（$0.5$） |
| 2PN | $1.0\times10^{-15}$（$1.2$） | $3.6\times10^{-15}$（$5.2$） |
| 3PN | $7.4\times10^{-14}$（$3.4$） | $1.0\times10^{-13}$（$19$） |

3PN では $\frac1\varepsilon$ を任意の定数に置き換えても結果は変わらない（$a$ が等速なら $R_{ab}$ は全微分で，$\ln r_{ab}$ の項も有限部分と合わせて全微分になる）．この確認が及ばないのは，重い側の物体の加速度・その時間微分を含む項である．それらは 2PN では §8.2 の一致で確かめられている．

### 8.5 検証：Living Review の運動方程式との照合

Blanchet の Living Review（[arXiv:1310.1528](https://arxiv.org/abs/1310.1528)v6）の式 (339) は，調和座標の 2 体の加速度を 3.5PN まで与える．その $G^1$ と $G^2$ の項（$c^{-6}$ まで）を，§7 と §8 のラグランジアンと突き合わせた（[`g2_eom_check.py`](pn3_scripts/g2_eom_check.py)）．

**方法**．ラグランジアンから加速度を解く（オーダー縮約する）のではなく，式 (339) の加速度を一般化された Euler–Lagrange 式に代入して 0 になることを見る．$L=L_0+GL_1+G^2L_2$，$E=\sum_n(-\frac d{dt})^n\partial L/\partial y^{(n)}=E_0+GE_1+G^2E_2$ とし，$x=1/c^2$ と書く．$E_0=-M(v)\,a$（$M=\partial^2L_0/\partial v\partial v=\sum_jx^jM_j$），$E_k=\sum_nx^nE_{k,n}$（$E$ は $L$ について線形），参照の加速度を $a=Ga_1+G^2a_2$，$a_k=\sum_mx^ma_{k,m}$ とすると，$G$ と $x$ の各次数で

$$
E_{1,N}(y,v,0,\dots)=\sum_{j+m=N}M_ja_{1,m},\qquad
\sum_{n+m=N}\frac{\partial E_{1,n}}{\partial J}\cdot\big(0,0,a_{1,m},Da_{1,m},D^2a_{1,m},\dots\big)+E_{2,N}(y,v,0,\dots)=\sum_{j+m=N}M_ja_{2,m} \tag{8.6}
$$

が成り立てばよい（$J=(y,v,a,\dot a,\dots)$，$D=v\cdot\partial_y$ は自由運動に沿った微分で，$G^1$ の解の高階微分を与える）．必要な計算は $E_{1,n}$ の値と方向微分が合わせて 10 回，$E_{2,N}$ が 3 回だけで，多項式の当てはめも入れ子の縮約も要らない．

**結果**（質量 1.3，0.7，乱数の配位）：

| 次数 | $G^1$ の残差（大きさ） | $G^2$ の残差（大きさ） |
|---|---|---|
| Newton | $6\times10^{-17}$（$0.3$） | – |
| 1PN | $4\times10^{-17}$（$0.2$） | $9\times10^{-16}$（$2$） |
| 2PN | $1\times10^{-17}$（$4\times10^{-2}$） | $1\times10^{-15}$（$0.5$） |
| 3PN | $4\times10^{-18}$（$1\times10^{-2}$） | $5\times10^{-16}$（$0.15$） |

- 3PN の $G^1$ の部分（式 (7.3)，$\dot{\boldsymbol a}$ まで含む）と $G^2$ の部分（式 (8.4)）は，両方の物体が動く一般の場合に式 (339) を再現する．§8.4 の試験粒子極限では届かなかった「重い側の加速度を含む項」も，これで $G^2$ の運動方程式に効く範囲では確かめられた．
- (8.4) の対数の項 $-2R_{ab}\ln r_{ab}$ は欠かせない．これを落とすと 3PN の $G^2$ の残差は $0.7$ になる．$R_{ab}$ は加速度について 1 次の項を含み，$\ln r_{ab}$ が掛かると全微分でなくなるので，$G^2$ の次数で運動方程式に有理式の項を与える．一方 $R_{ab}/\varepsilon$ の寄与は 0（全微分と加速度の 2 次の和だから）．式 (339) の $G^2$ の項に対数も $r_0'$ も現れないことと合う．

### 8.6 まだ無い部分

- $G^2$ の 3 体項（頂点の 3 本が別々の粒子）：$\int d^dx\,r_a^pr_b^qr_c^s$ 型の 3 点積分が必要．
- $G^3v^2$：$S_F|_{G^3}=\frac16J_3h_1^3+V_4(h_1)+\frac12S_2K^{-1}S_2$（$S_2=J_2h_1+V_3'(h_1)$ は $h_2$ のソース）．このうち $V_3'K^{-1}V_3'$ の「2 つの頂点のそれぞれに $a$ と $b$ が 1 本ずつ付く」項だけが (8.3) の型に落ちず，2 ループ型の積分になる．
- $G^4$（静的）：$m_a^4m_b$ は試験粒子極限で決まる．$m_a^3m_b^2$ が本質的に新しい．

## 9. 次の手順

1. $G^3$ の部分のうち (8.3) の型で計算できる項（$\frac16J_3h_1^3$，$V_4(h_1)$，$S_2K^{-1}S_2$ の入れ子になる部分）．
2. 2 ループ型の積分．運動量空間では整数べきの質量 0 の 2 点関数で，部分積分の関係式で $\Gamma$ 関数に帰着する．
3. $G^4$ の $m_a^3m_b^2$．
4. 極がずらしで消えることの確認，Lorentz 不変性（残差 $\propto c^{-8}$），円軌道のエネルギーによる検証．
5. 3 体項．
