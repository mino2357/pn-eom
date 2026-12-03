# 3PN の Fokker 作用：作用の展開と構造（第 1 部）

[`fokker_2pn.md`](fokker_2pn.md) の方法（調和ゲージの Fokker 作用）を 3PN に進める．**2 体の 3PN ラグランジアンは全部の部分が得られ，文献の運動方程式と照合済みである（§14，§17）．3 体に固有の 3PN の項はまだ無い．**ここまでに行ったこと：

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
| $G^n$ の $m_a^nm_b$ の部分の一般的な方法（§9），$G^3$ の $m_a^3m_b$，$G^4$ の $m_a^4m_b$ | 済（試験粒子極限で検証．$G^3$ の極は $G^2$ で決まるずらしと相殺） |
| 2 ループ型の積分の道具（§10），運動量空間の計算系（§11） | 済（2PN の静的な積分，$G^2$ の 2PN までで検証） |
| $G^3$ の $m_a^2m_b^2$（§12） | 済（静的な項は 2PN の値 3 を再現．3PN の項は式 (12.7)．極なし） |
| Lorentz 不変性による検査（§13） | 済（$G^1$，$G^2$，$G^3$ の得られた部分すべてで合格） |
| $G^3$ の全体の照合（§14） | 済（Living Review 式 (339) の $G^3$ の項を 2PN，3PN で再現．未知数は世界線のずらしの定数だけ） |
| 検査の仕組みと検出力の測定（§15） | 済（3PN の 2 体の $G^3$ までで，未検出は 3PN の運動方程式に効かない double zero の 2 方向だけ） |
| 自動生成の計算系（§16）：係数の型，任意次数の頂点，図の和の自動生成，任意のループ数の還元 | 静的な部分は済（$G^1$–$G^3$ の静的な値と $G^4m_a^4m_b=-\frac38$ を再現）．時間微分は未 |
| $G^4$ の静的な項（§16.2） | 済（式 (16.6)：$m_a^3m_b^2$ の係数 $-6$．極なし） |
| $G^4$ の運動方程式での照合（§17） | 済（自由な定数なしで式 (339) の $G^4$ の項を再現．2 体の 3PN は全部の部分が照合済み） |
| 3 体の項（$G^2$ の 3PN，$G^3$，$G^4$），自動生成の計算系の時間微分 | 未 |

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

この節の式変形は手で追える形で書く．計算機代数に任せた部分は，何を入力し，どの規則を機械的に適用したかを書き，低次の場合を手計算で示す．

### 8.1 作用の $G$ 展開

作用を場 $h$ のべきで分ける：

$$
S[h;y]=\underbrace{-\tfrac12\,h\!\cdot\!Kh}_{\text{場の 2 次}}+\underbrace{J_1\!\cdot\!h+\tfrac12J_2\!\cdot\!hh+\cdots}_{\text{質点の作用の }h\text{ 展開}}+\underbrace{V_3(h)+V_4(h)+\cdots}_{\text{場の自己相互作用}}+S_{\rm free}[y]. \tag{8.1}
$$

$K$ は 2 次形式の核（下で $\Box$ に比例することを示す），$J_n$ は粒子の軌道だけで決まる．$J_n\propto m$，$K,V_n\propto1/G$ である．場の方程式 $\delta S/\delta h=0$ は

$$
Kh=J_1+J_2h+V_3'(h)+\cdots .
$$

これを $h=h_1+h_2+\cdots$（$h_n\propto G^n$）で解くと $Kh_1=J_1$，$Kh_2=J_2h_1+V_3'(h_1)$．(8.1) に代入して $G$ の次数で分ける．

- $G^1$：$-\frac12h_1Kh_1+J_1h_1=\frac12J_1h_1$（$Kh_1=J_1$ を使った）．§7 の (7.1)．
- $G^2$：$h_2$ を含む項は $-h_1Kh_2+J_1h_2=(J_1-Kh_1)h_2=0$．残りは

$$
S_F\big|_{G^2}=V_3(h_1)+\tfrac12J_2\,h_1h_1 . \tag{8.2}
$$

$h_2$ は不要で，線形場 $h_1$ だけで決まる．ただし (8.2) は $h_1$ について 3 次・2 次なので，$h_1$ の誤差は 1 次で効く．§1 の切り詰めた場ではなく，$h_1$ を必要な PN 次数まで正確に使う．

### 8.2 2 次形式と線形場

$\mathfrak g^{\alpha\beta}=\eta^{\alpha\beta}+h^{\alpha\beta}$ の逆行列は，添字を $\eta$ で上げ下げして

$$
\mathfrak g_{\alpha\beta}=\eta_{\alpha\beta}-h_{\alpha\beta}+h_{\alpha\gamma}h^\gamma{}_\beta-\cdots . \tag{8.3}
$$

作用密度（[`fokker_2pn.md`](fokker_2pn.md) 式 (1.1)，$d$ 次元では $\frac12\to c_d:=\frac1{d-1}$）

$$
\mathcal L=-\tfrac12\big(\mathfrak g_{\alpha\mu}\mathfrak g_{\beta\nu}-c_d\,\mathfrak g_{\alpha\beta}\mathfrak g_{\mu\nu}\big)\mathfrak g^{\rho\sigma}\partial_\rho h^{\alpha\beta}\partial_\sigma h^{\mu\nu}+\mathfrak g_{\alpha\beta}\big(\partial_\mu h^{\alpha\nu}\partial_\nu h^{\beta\mu}-\partial_\mu h^{\alpha\mu}\partial_\nu h^{\beta\nu}\big)
$$

に (8.3) を入れる．微分の付いた因子がすでに 2 個あるので，$h$ の 2 次の部分は係数をすべて $\eta$ に置いたもの：

$$
\mathcal L_2=-\tfrac12\big(\partial_\rho h_{\mu\nu}\partial^\rho h^{\mu\nu}-c_d\,\partial_\rho h\,\partial^\rho h\big)+\partial_\mu h^{\alpha\nu}\partial_\nu h_\alpha{}^\mu-\partial_\mu h^{\alpha\mu}\partial_\nu h_\alpha{}^\nu,\qquad h:=\eta_{\mu\nu}h^{\mu\nu}. \tag{8.4}
$$

最後の 2 項は部分積分で互いに打ち消す（$\partial_\mu h^{\alpha\nu}\partial_\nu h_\alpha{}^\mu\simeq-h^{\alpha\nu}\partial_\mu\partial_\nu h_\alpha{}^\mu\simeq\partial_\nu h^{\alpha\nu}\partial_\mu h_\alpha{}^\mu$）．したがって

$$
S_2=\frac{c^4}{32\pi G}\int d^{d+1}x\,\Big[-\tfrac12\partial_\rho h_{\mu\nu}\partial^\rho h^{\mu\nu}+\tfrac{c_d}2\partial_\rho h\,\partial^\rho h\Big],\qquad
\frac{\delta S_2}{\delta h^{\mu\nu}}=\frac{c^4}{32\pi G}\Big[\Box h_{\mu\nu}-c_d\,\eta_{\mu\nu}\Box h\Big].
$$

質点側．計量は $g_{\mu\nu}=(-\det\mathfrak g^{\cdot\cdot})^{c_d}\,\mathfrak g_{\mu\nu}$（$\det\mathfrak g^{\mu\nu}=g$，$\sqrt{-g}=(-\det\mathfrak g^{\cdot\cdot})^{1/(d-1)}$ から）．$-\det(\eta+h)=1+h+\mathcal O(h^2)$ と (8.3) から

$$
g_{\mu\nu}=\eta_{\mu\nu}-h_{\mu\nu}+c_d\,\eta_{\mu\nu}h+\mathcal O(h^2),\qquad
\delta S_m=\tfrac12\int T^{\mu\nu}\delta g_{\mu\nu}=-\tfrac12\int\big[T_{\mu\nu}-c_d\,\eta_{\mu\nu}T\big]\delta h^{\mu\nu}.
$$

$\delta S_2+\delta S_m=0$ は $X_{\mu\nu}-c_d\eta_{\mu\nu}X=0$（$X_{\mu\nu}=\frac{c^4}{32\pi G}\Box h_{\mu\nu}-\frac12T_{\mu\nu}$）の形で，トレースを取ると $(1-c_d(d+1))X=0$，よって $X_{\mu\nu}=0$：

$$
\Box h_1^{\mu\nu}=\frac{16\pi G}{c^4}T^{\mu\nu},\qquad T^{\mu\nu}=\sum_bm_b\gamma_bv_b^\mu v_b^\nu\,\delta(\boldsymbol x-\boldsymbol y_b),\quad v_b^\mu=(c,\boldsymbol v_b). \tag{8.5}
$$

**時間対称な解**．Fokker 作用は保存的な部分を与えるので，(8.5) を遅延解と先進解の平均で解く．$\Box=\Delta-c^{-2}\partial_t^2$ を形式的に逆に解くと $\Box^{-1}=\sum_{k\ge0}c^{-2k}\partial_t^{2k}\Delta^{-k-1}$．3 次元では $\Delta^{-1}\delta=-\frac1{4\pi r}$，$\Delta r^\lambda=\lambda(\lambda+1)r^{\lambda-2}$ から $\Delta^{-k-1}\delta=-\frac1{4\pi}\frac{r^{2k-1}}{(2k)!}$．時間微分は固定した場の点 $\boldsymbol x$ で取る．よって

$$
h_b^{\mu\nu}(\boldsymbol x,t)=-\frac{4Gm_b}{c^4}\sum_{k\ge0}\frac1{(2k)!\,c^{2k}}\,\partial_t^{2k}\Big[\gamma_bv_b^\mu v_b^\nu\,r_b^{2k-1}\Big],\qquad r_b=|\boldsymbol x-\boldsymbol y_b(t)|. \tag{8.6}
$$

成分の大きさは $h^{00}\sim c^{-2}$，$h^{0i}\sim c^{-3}$，$h^{ij}\sim c^{-4}$．時間微分の具体形（$\boldsymbol n=(\boldsymbol x-\boldsymbol y)/r$）：

$$
\partial_tr=-(nv),\qquad\partial_t\boldsymbol n=-\frac{\boldsymbol v-\boldsymbol n(nv)}r,\qquad\partial_t^2r=\frac{v^2-(nv)^2}r-(na).
$$

たとえば $h^{00}$ の最初の 2 項は，$\gamma=1+\frac{v^2}{2c^2}+\cdots$ を入れて

$$
h_b^{00}=-\frac{4Gm_b}{c^2}\Big\{\frac1{r_b}+\frac1{c^2}\Big[\frac{2v_b^2-(n_bv_b)^2}{2r_b}-\frac{(n_ba_b)}2\Big]+\mathcal O(c^{-4})\Big\}.
$$

$k=2$ の項 $\frac1{24c^4}\partial_t^4(\gamma r^3)$ は位置の 4 階微分 $\ddot{\boldsymbol a}$ まで含む．実装では各ポテンシャルを「$\boldsymbol y_b$ についての微分演算子 × $r_b$ のべき」の和

$$
h_b^{\mu\nu}=-4Gm_b\sum_{k,N}C^{\mu\nu}_{k,N}(\boldsymbol v_b,\boldsymbol a_b,\dots)\,\partial_{y_b}^N\,r_b^{2k-1} \tag{8.7}
$$

の形で持つ（$N$ は多重指数）．$\partial_t$ は係数 $C$ に作用する部分（$\boldsymbol v\to\boldsymbol a$ など）と，$r_b$ に $\boldsymbol v_b\cdot\partial_{y_b}$ として作用する部分に分かれる．場の点での微分は $\partial_{x^i}r_b^p=-\partial_{y_b^i}r_b^p$．

### 8.3 3 点頂点

(8.3) を $\mathcal L$ に入れて $h$ の 3 次を集める．係数 $\mathfrak g_{\alpha\mu}\mathfrak g_{\beta\nu}-c_d\mathfrak g_{\alpha\beta}\mathfrak g_{\mu\nu}$ の 1 次の部分は

$$
-h_{\alpha\mu}\eta_{\beta\nu}-\eta_{\alpha\mu}h_{\beta\nu}+c_d\,h_{\alpha\beta}\eta_{\mu\nu}+c_d\,\eta_{\alpha\beta}h_{\mu\nu},
$$

これを $\partial_\rho h^{\alpha\beta}\partial^\rho h^{\mu\nu}$ と縮約すると $-2h_{\alpha\mu}\partial_\rho h^{\alpha\beta}\partial^\rho h^\mu{}_\beta+2c_dh_{\alpha\beta}\partial_\rho h^{\alpha\beta}\partial^\rho h$．$\mathfrak g^{\rho\sigma}$ の 1 次は $h^{\rho\sigma}$，第 2 項の $\mathfrak g_{\alpha\beta}$ の 1 次は $-h_{\alpha\beta}$．まとめて

$$
\begin{aligned}
\mathcal L_3=\ &-\tfrac12h^{\rho\sigma}\big(\partial_\rho h_{\mu\nu}\partial_\sigma h^{\mu\nu}-c_d\,\partial_\rho h\,\partial_\sigma h\big)
+h_{\alpha\mu}\,\partial_\rho h^{\alpha\beta}\partial^\rho h^\mu{}_\beta-c_d\,h_{\alpha\beta}\,\partial_\rho h^{\alpha\beta}\partial^\rho h\\
&-h_{\alpha\beta}\big(\partial_\mu h^{\alpha\nu}\partial_\nu h^{\beta\mu}-\partial_\mu h^{\alpha\mu}\partial_\nu h^{\beta\nu}\big),\qquad V_3(h)=\frac{c^4}{32\pi G}\int d^{d}x\,\mathcal L_3 .
\end{aligned}\tag{8.8}
$$

（$d=3$ で成分に展開すると 568 項．(8.4)，(8.8) が成分の直接展開と一致することは [`vertex_formula_check.py`](pn3_scripts/vertex_formula_check.py) で確認した．）

### 8.4 例：1PN の $G^2$ の項を手で計算する

最低次では $h^{00}=:h$ だけが効き（$h^{0i},h^{ij}$ と時間微分は $c$ のべきが高い），$h_{00}=h$，$h^0{}_0=-h$，トレース $\eta_{\mu\nu}h^{\mu\nu}=-h$．(8.8) の各項：

- $h^{\rho\sigma}\partial_\rho\cdot\partial_\sigma\cdot$：$\rho=\sigma=0$ だけで，時間微分 2 個．高次．
- $h_{\alpha\mu}\partial_\rho h^{\alpha\beta}\partial^\rho h^\mu{}_\beta$：$\alpha=\mu=\beta=0$ で $h\,\partial_kh\,\partial_k(-h)=-h(\partial_kh)^2$．
- $-c_dh_{\alpha\beta}\partial_\rho h^{\alpha\beta}\partial^\rho h$：$-c_d\,h\,\partial_kh\,\partial_k(-h)=+c_dh(\partial_kh)^2$．
- 第 2 行：微分の添字が場の添字 0 と縮約するので時間微分．高次．

よって $\mathcal L_3\to-(1-c_d)\,h(\partial_kh)^2=-\frac12h(\partial_kh)^2$（$d=3$）．$h=-\frac4{c^2}(\phi_a+\phi_b)$，$\phi_a=Gm_a/r_a$ を入れると

$$
V_3=\frac{c^4}{32\pi G}\Big(-\frac12\Big)\Big(-\frac4{c^2}\Big)^3\int d^3x\,\phi(\partial_k\phi)^2=\frac1{\pi Gc^2}\int d^3x\,(\phi_a+\phi_b)\big(\partial_k\phi_a+\partial_k\phi_b\big)^2 .
$$

$m_a^2m_b$ に比例する部分は $2\phi_a\,\partial_k\phi_a\partial_k\phi_b+\phi_b(\partial_k\phi_a)^2$．積分は

$$
\int\frac1{r_a}\partial_k\frac1{r_a}\,\partial_k\frac1{r_b}\,d^3x=\frac12\int\partial_k\frac1{r_a^2}\,\partial_k\frac1{r_b}\,d^3x=-\frac12\int\frac1{r_a^2}\Delta\frac1{r_b}\,d^3x=\frac{2\pi}{r_{ab}^2},\qquad
\int\frac1{r_b}\Big(\partial_k\frac1{r_a}\Big)^2d^3x=\int\frac{d^3x}{r_a^4r_b}=-\frac{2\pi}{r_{ab}^2}.
$$

2 つ目は Riesz の公式（§8.5）で $\alpha=-4,\beta=-1$：$\pi^{3/2}\frac{\Gamma(-\frac12)\Gamma(1)\Gamma(1)}{\Gamma(2)\Gamma(\frac12)\Gamma(\frac12)}=\pi^{3/2}\cdot\frac{-2\sqrt\pi}{\pi}=-2\pi$．（$r_a\to0$ でべき的に発散する積分の解析接続による値である．）したがって

$$
V_3\big|_{m_a^2m_b}=\frac{G^2m_a^2m_b}{\pi c^2}\Big[2\cdot\frac{2\pi}{r_{ab}^2}-\frac{2\pi}{r_{ab}^2}\Big]=\frac{2G^2m_a^2m_b}{c^2r_{ab}^2}.
$$

質点側．$h^{00}=h$ だけのとき $\det\mathfrak g^{\cdot\cdot}=-(1-h)$，$\mathfrak g_{00}=-1/(1-h)$ なので，$d=3$ で $g_{00}=-(1-h)^{-1/2}$．静止に近い粒子 $b$ のラグランジアンは $-m_bc^2\sqrt{-g_{00}}=-m_bc^2(1-h)^{-1/4}$．$h=-4\phi_a/c^2$ を入れて展開すると

$$
-m_bc^2\Big(1+\frac{4\phi_a}{c^2}\Big)^{-1/4}=-m_bc^2+m_b\phi_a-\frac5{2c^2}m_b\phi_a^2+\cdots,
$$

2 次の項が $\frac12J_2h_1h_1=-\frac52\frac{G^2m_a^2m_b}{c^2r_{ab}^2}$．(8.2) の和は

$$
\frac{G^2m_a^2m_b}{c^2r_{ab}^2}\Big(2-\frac52\Big)=-\frac{G^2m_a^2m_b}{2c^2r_{ab}^2},
$$

これは 1PN ラグランジアンの $-\frac12\sum_am_aU_a^2$ の $m_a^2m_b$ の部分（$-\frac12m_b(Gm_a/r_{ab})^2$）に等しい．

### 8.5 一般の次数：積分の型と計算規則

(8.2) の $m_a^2m_b$ の項は

- 頂点 (8.8) の 3 本のうち 2 本が粒子 $a$，1 本が $b$ のもの（3 通りの割り当ての和），
- 粒子 $b$ のラグランジアンの $h$ について 2 次の部分に $h_a$ を 2 つ入れたもの（$g_{\mu\nu}=(-\det\mathfrak g^{\cdot\cdot})^{c_d}\mathfrak g_{\mu\nu}$ を $h$ の 2 次まで展開し，$-m_bc^2\sqrt{-g_{\mu\nu}v_b^\mu v_b^\nu/c^2}$ を展開する．§8.4 の一般化）

の和である．3 本とも同じ粒子の項は尺度のない積分で，次元正則化で 0．

**頂点の積分**．$a$ の 2 本は (8.7) の形の式の積で，$\boldsymbol\rho=\boldsymbol x-\boldsymbol y_a$ の成分の単項式と $r_a$ のべきの和に書ける：

$$
\partial_{y_a}^{N}r_a^{p}\cdot\partial_{y_a}^{N'}r_a^{p'}=\sum_{M,\gamma}c_{M,\gamma}\,\rho^M\,r_a^\gamma,\qquad\partial_{y_a^i}\big(\rho^Mr_a^\gamma\big)=-M_i\,\rho^{M-e_i}r_a^\gamma-\gamma\,\rho^{M+e_i}r_a^{\gamma-2}. \tag{8.9}
$$

$b$ の 1 本は (8.7) のまま微分演算子を積分の外に出す．必要な積分は

$$
I^M(\gamma,s):=\int d^3x\,\rho^M\,r_a^\gamma\,r_b^s \tag{8.10}
$$

だけになる．$M=0$ は Riesz の公式で，一般の $M$ は次の漸化式で $M=0$ に落とす．$\rho^ir_a^\gamma=\frac1{\gamma+2}\partial_{x^i}r_a^{\gamma+2}$ を使って部分積分する（$\rho^{M}=\rho^i\rho^{M-e_i}$）：

$$
I^M(\gamma,s)=\frac1{\gamma+2}\int\partial_{x^i}\big(r_a^{\gamma+2}\big)\rho^{M-e_i}r_b^s
=-\frac1{\gamma+2}\int r_a^{\gamma+2}\Big[(M_i-1)\rho^{M-2e_i}r_b^s+\rho^{M-e_i}\partial_{x^i}r_b^s\Big],
$$

$\partial_{x^i}r_b^s=-\partial_{y_b^i}r_b^s$ で $\partial_{y_b^i}$ を積分の外に出すと

$$
I^{M}(\gamma,s)=\frac1{\gamma+2}\Big[\partial_{y_b^i}I^{M-e_i}(\gamma+2,s)-(M_i-1)\,I^{M-2e_i}(\gamma+2,s)\Big]. \tag{8.11}
$$

**Riesz の公式の導出**．$d$ 次元で $r^\alpha$ の Fourier 変換は $\int d^dx\,e^{-ik\cdot x}r^\alpha=f(\alpha)\,k^{-\alpha-d}$，$f(\alpha)=2^{\alpha+d}\pi^{d/2}\Gamma(\frac{\alpha+d}2)/\Gamma(-\frac\alpha2)$．$\int d^dx\,r_a^\alpha r_b^\beta$ は $r^\alpha$ と $r^\beta$ のたたみ込みを $\boldsymbol y_a-\boldsymbol y_b$ で評価したものなので，Fourier 空間では積 $f(\alpha)f(\beta)k^{-\alpha-\beta-2d}$．逆変換は同じ公式を逆に読んで $k^{-\lambda}\mapsto r^{\lambda-d}/f(\lambda-d)$．$\lambda=\alpha+\beta+2d$ として

$$
\int d^dx\,r_a^\alpha r_b^\beta=\frac{f(\alpha)f(\beta)}{f(\alpha+\beta+d)}\,r_{ab}^{\alpha+\beta+d}
=\pi^{d/2}\frac{\Gamma(\frac{\alpha+d}2)\Gamma(\frac{\beta+d}2)\Gamma(-\frac{\alpha+\beta+d}2)}{\Gamma(-\frac\alpha2)\Gamma(-\frac\beta2)\Gamma(\frac{\alpha+\beta+2d}2)}\,r_{ab}^{\alpha+\beta+d} \tag{8.12}
$$

（2 のべきは $2^{\alpha+d}2^{\beta+d}/2^{\alpha+\beta+2d}=1$）．積分が収束しない指数では解析接続で定義する．

**PN 次数の勘定**．$\epsilon=1/c$ の重みを $h^{00}:2$，$h^{0i}:3$，$h^{ij}:4$，$\partial_t:1$ とし，(8.6) の $k$ 番目の項はさらに $2k$．$V_3$ の前の $c^4$ と合わせて，頂点の単項式の重みと 3 本の $k$ の和が $n$ のとき $c^{-(n-4)}$ に寄与する．1PN は $n=6$（§8.4 の 3 項），2PN は $n=8$，3PN は $n=10$（$d=3$ の頂点の単項式は重み 10 以下で 256 項）．

実装：[`g2.py`](pn3_scripts/g2.py)．(8.7)，(8.9)，(8.11)，(8.12) を順に適用するだけである．

### 8.6 2PN までの結果

| 次数 | 結果 |
|---|---|
| 1PN | $G^2m_a^2m_b$ の係数 $-1/(2r_{ab}^2)$（§8.4 の手計算と一致） |
| 2PN | [`fokker_2pn.md`](fokker_2pn.md) 式 (5.3)–(5.4) の $G^2$ の 2 体部分と，一般化された Euler–Lagrange 式が任意の $(y,v,a,\dot a,\ddot a)$ で一致（差 $1\times10^{-14}$，大きさ 7．[`g2_check.py`](pn3_scripts/g2_check.py)） |

2PN の $G^2$ の部分は，[`fokker_2pn.md`](fokker_2pn.md) の還元（場の方程式で粒子位置の値に落とす方法）とは別の経路で確かめられた．2 つのラグランジアンは全微分だけ違いうるので，比べるのは Euler–Lagrange 式である．

### 8.7 3PN：無限遠の対数発散と次元正則化

**発散の出どころ**．(8.12) は $\Gamma(-\frac{\alpha+\beta+d}2)$ が極をもつとき，すなわち $\alpha+\beta+3=0,2,4,\dots$ のとき $d=3$ で発散する．これは $|\boldsymbol x|\to\infty$ で被積分関数が $r^{\alpha+\beta}$，体積要素が $r^2dr$ で，$r^{\alpha+\beta+2}$ の展開の途中に $r^{-1}$ が現れることに対応する（無限遠の対数発散）．1PN，2PN では現れない．3PN で現れる理由：(8.6) の $k=2$ の項は遠方で

$$
\partial_t^4r^3=-3r^2\,(n\ddot a)+\mathcal O(r),
$$

と増大し，これと $\partial r_a^{-1}\,\partial r_b^{-1}\sim r^{-4}$ の積が $r^{-2}$．先頭は奇関数で角度積分が消え，次の項が $r^{-3}$ になる．$k=1$ の項 2 個と $k=0$ の項 1 個の積（$r^0\cdot r^{-1}\cdot r^{-2}$）も同じ．時間微分の数から，係数は加速度の 2 次，または速度と $\dot{\boldsymbol a}$，位置と $\ddot{\boldsymbol a}$ の積になる．

$d=3$ のまま $r_a^\gamma\to r_a^{\gamma+\eta}$ と解析接続すると $1/\eta$ の極が残る（留数は下の (8.16) の $-2$ 倍）．極があると有限部分は正則化の仕方に依存する．実際，粒子 $a$ のまわりの $r_a^\eta$ で正則化するか $b$ のまわりで正則化するかで，無限遠では $r_a^\eta=r^\eta(1-\eta\,\boldsymbol n\cdot\boldsymbol y_a/r+\cdots)$ の違いがあり，$r^{-2}$ の奇関数の項と組んで有限の差を生む．並進不変な正則化として次元正則化を使う．

**$d=3+\varepsilon$ での変更点**．

(i) ポテンシャル．$\Delta u=-4\pi\delta^{(d)}$ の解は $u=\tilde k\,r^{2-d}$，$\tilde k=\Gamma(\frac{d-2}2)/\pi^{\frac{d-2}2}$．$\Delta r^\lambda=\lambda(\lambda+d-2)r^{\lambda-2}$ を $\lambda=2k+2-d$ に使うと $\lambda+d-2=2k$ なので

$$
\Delta^{-k}r^{2-d}=c_k\,r^{2k+2-d},\qquad c_k=\prod_{j=1}^k\frac1{2j\,(2j+2-d)}=\prod_{j=1}^k\frac1{2j\,(2j-1-\varepsilon)} \tag{8.13}
$$

（$d=3$ で $c_k=1/(2k)!$）．(8.6) は $r_b^{2k-1}/(2k)!\to\tilde k\,c_k\,r_b^{2k-1-\varepsilon}$ となる．

(ii) 積分．(8.12) を $d=3+\varepsilon$，$\alpha=\gamma-2\varepsilon$（$a$ の 2 本の積），$\beta=s-\varepsilon$ で使う．(8.9) は指数を $\gamma-2\varepsilon$ などに読み替え，(8.11) は分母が $\gamma+2-2\varepsilon$ になるだけで同じ形で成り立つ（成分ごとの恒等式）．結果は $r_{ab}^{\,q-2\varepsilon}$ に比例する．

(iii) 頂点．(8.8) の $c_d=\frac1{2+\varepsilon}$．また，微分の添字どうしの縮約（(8.8) の $\partial_\rho\cdots\partial^\rho$ の空間部分）は余分な $d-3$ 次元にも走る．粒子の位置・速度などは 3 次元部分空間に置けるので，余分な方向の成分をもつのは $\boldsymbol\rho_\perp$ だけで，現れるのは $\sum_{i>3}\partial_iA\,\partial_iB$ の形だけである．(8.11) は余分な方向の 1 成分 $\rho_p$ についても成り立ち，等方性から $\int\rho_p^2(\cdots)=\frac1{d-3}\int|\boldsymbol\rho_\perp|^2(\cdots)$．したがって「余分な方向を代表する成分 $p$ を 1 つ加え，その縮約に重み $d-3=\varepsilon$ を付ける」ことで正しく数えられる．この項は極に掛かったときだけ有限部分に効く．

(iv) 質点側の 2 次の項は極をもたないので $d=3$ の式でよい．

(v) 定数のまとめ方．$G=G_{\rm N}\ell_0^\varepsilon$（$\ell_0$：長さの次元をもつ定数）．各ポテンシャルは $G\tilde k\,r^{-\varepsilon}$ の因子をもつので，$(G_{\rm N}\tilde k)^2(\ell_0/r_{ab})^{2\varepsilon}$ を括り出す．$\ln\tilde k=\ln\Gamma(\frac{1+\varepsilon}2)-\frac{1+\varepsilon}2\ln\pi$ を展開すると

$$
\tilde k=1+\frac\varepsilon2\big[\psi(\tfrac12)-\ln\pi\big]+\mathcal O(\varepsilon^2)=1-\frac\varepsilon2\ln\bar q+\mathcal O(\varepsilon^2),\qquad\bar q:=4\pi e^{\gamma_{\rm E}}
$$

（$\psi(\frac12)=-\gamma_{\rm E}-2\ln2$）．よって留数 $R$ の項は

$$
R\,\frac1\varepsilon\,\tilde k^2\Big(\frac{\ell_0}{r_{ab}}\Big)^{2\varepsilon}=R\Big[\frac1\varepsilon-2\ln\frac{r_{ab}\,\bar q^{1/2}}{\ell_0}\Big]+\mathcal O(\varepsilon). \tag{8.14}
$$

頂点の 3 本目の $\tilde k$ と (8.12) の $\Gamma$ 関数・$\pi^{d/2}$ の展開から出る $\gamma_{\rm E},\ln\pi,\ln2$ は，足し上げると有限部分から消える（計算結果として確認．個々の積分の値は §8.8 の表）．

$\varepsilon$ への依存はすべて打ち切った Laurent 級数（$\varepsilon^{-2}$ から $\varepsilon^{1}$）で持ち，$\Gamma(z_0+c\varepsilon)$（$z_0$ は整数か半整数）は $\Gamma(1+x)=\exp(-\gamma_{\rm E}x+\frac{\pi^2}{12}x^2-\cdots)$，$\Gamma(\frac12+x)=\sqrt\pi\exp(\psi(\frac12)x+\frac{\pi^2}4x^2-\cdots)$ と漸化式 $\Gamma(z+1)=z\Gamma(z)$ から展開する．実装：[`g2d.py`](pn3_scripts/g2d.py)．1PN，2PN では極がなく，$\varepsilon\to0$ で $d=3$ の結果と厳密に一致する（回帰確認）．

### 8.8 極の組み立て

**極をもつ基本積分**．$\int d^dx\,r_a^{\gamma-2\varepsilon}r_b^{s-\varepsilon}=\mathcal R(\gamma,s)\,r_{ab}^{\gamma+s+3-2\varepsilon}$ は $\gamma+s+3\ge0$ が偶数のとき極をもつ．(8.12) を展開した値の例：

| $\gamma$ | $s$ | $\mathcal R(\gamma,s)/\pi$ |
|---|---|---|
| $-2$ | $-1$ | $\frac2\varepsilon+2+\ln\bar q+\mathcal O(\varepsilon)$ |
| $-2$ | $1$ | $\frac2{3\varepsilon}+\frac89+\frac13\ln\bar q$ |
| $-2$ | $3$ | $\frac2{5\varepsilon}+\frac{17}{25}+\frac15\ln\bar q$ |
| $-4$ | $1$ | $\frac2\varepsilon-4+\ln\bar q$ |
| $-4$ | $3$ | $\frac4\varepsilon-4+2\ln\bar q$ |
| $-6$ | $3$ | $\frac2\varepsilon-\frac{19}3+\ln\bar q$ |

（$\ln\bar q=\gamma_{\rm E}+\ln\pi+2\ln2$．）$\mathcal R(-4,-1)=-2\pi$ など $\gamma+s+3<0$ のものは有限．(8.11) で $\gamma+2-2\varepsilon$ が 0 に近づく場合（$\gamma=-2$）は割り算が $-\frac1{2\varepsilon}$ になり，$1/\Gamma(-\frac{\gamma+2}2+\varepsilon)$ の零点と相殺するかどうかを Laurent 級数が自動的に処理する．

**留数の内訳**．3PN（$n=10$）の極の係数を，頂点の単項式の重みと 3 本のポテンシャルの次数 $(k_a,k_a';k_b)$ ごとに集める．留数は $r_{ab}^0$ に比例する位置・速度・加速度…の 2 次式で，全微分を除くと $c_1a_a^2+c_2\,\boldsymbol a_a\cdot\boldsymbol a_b+c_3a_b^2$ の形に一意に書ける（規則：$\boldsymbol v\cdot\dot{\boldsymbol a}\simeq-a^2$，$\ddot{\boldsymbol a}_a\cdot(\boldsymbol y_a-\boldsymbol y_b)\simeq-\dot{\boldsymbol a}_a\cdot(\boldsymbol v_a-\boldsymbol v_b)\simeq a_a^2-\boldsymbol a_a\cdot\boldsymbol a_b$ など．実装では留数の Euler–Lagrange 式 $2c_1\ddot{\boldsymbol a}_a+c_2\ddot{\boldsymbol a}_b$ と $c_2\ddot{\boldsymbol a}_a+2c_3\ddot{\boldsymbol a}_b$ から読む）．[`g2_pole_breakdown.py`](pn3_scripts/g2_pole_breakdown.py) の出力：

| 頂点の重み | $(k_a,k_a')$ | $k_b$ | $c_1$ | $c_2$ | $c_3$ |
|---|---|---|---|---|---|
| 6 | (0,0) | 2 | 0 | $\frac13$ | 0 |
| 6 | (0,1) | 1 | 0 | $\frac23$ | 0 |
| 6 | (0,2) | 0 | $\frac13$ | $\frac13$ | 0 |
| 6 | (1,1) | 0 | $\frac13$ | 0 | 0 |
| 8 | (0,0) | 1 | 0 | $-\frac{13}3$ | 0 |
| 8 | (0,1) | 0 | $-\frac{13}3$ | $-\frac{13}3$ | 0 |
| 合計 | | | $-\frac{11}3$ | $-\frac{22}3$ | 0 |

重み 6 の行は $h^{00}$ 3 本の静的な頂点（§8.4 と同じ $-\frac12h(\partial h)^2$）に高次のポテンシャルを入れたもの，重み 8 の行は $h^{0i}$ や時間微分を 1 組含む頂点である．留数が 0 の組み合わせ（$(0,0;1)$ の重み 6 など）は省いた．

### 8.9 3PN の結果

$$
L^{(6)}\big|_{G^2,\ 2\text{ 体型}}=\sum_{a\neq b}G_{\rm N}^2m_a^2m_b\Big\{F_{ab}+R_{ab}\Big[\frac1\varepsilon-2\ln\frac{r_{ab}\,\bar q^{1/2}}{\ell_0}\Big]\Big\}, \tag{8.15}
$$

$$
\begin{aligned}
R_{ab}=\ &\frac{13}3(\boldsymbol v_a\cdot\dot{\boldsymbol a}_a)+\frac53(\boldsymbol v_a\cdot\dot{\boldsymbol a}_b)+\frac53(\dot{\boldsymbol a}_a\cdot\boldsymbol v_b)+\frac43(\boldsymbol v_b\cdot\dot{\boldsymbol a}_b)
-\frac13a_a^2-2(\boldsymbol a_a\cdot\boldsymbol a_b)+\frac13a_b^2+(\ddot{\boldsymbol a}_a-\ddot{\boldsymbol a}_b)\cdot(\boldsymbol y_a-\boldsymbol y_b)\\
\simeq\ &-\frac{11}3\big(a_a^2+2\,\boldsymbol a_a\cdot\boldsymbol a_b\big)\quad(\text{全微分を除いて}).
\end{aligned}\tag{8.16}
$$

（$\simeq$ の確認：§8.8 の規則で $a_a^2$ の係数は $-\frac{13}3-\frac13+1=-\frac{11}3$，$\boldsymbol a_a\cdot\boldsymbol a_b$ は $-\frac53-\frac53-2-1-1=-\frac{22}3$，$a_b^2$ は $-\frac43+\frac13+1=0$．）

- $F_{ab}$ は有理係数だけの式で，成分表示で 1689 項，$\ddot{\boldsymbol a}$ までを含む．[`g2_pair_data.py`](pn3_scripts/g2_pair_data.py) に収めた．回転不変な形への整理はまだである．
- $d=3$ の解析接続で得た有限部分との差は，全微分を除いて $\frac{163}{18}a_a^2+\frac{209}{18}\boldsymbol a_a\cdot\boldsymbol a_b$ で，(8.16) に比例しない．

**極の構造**．(8.16) を 2 つの順序で足すと，$m_a^2m_b(a_a^2+2\boldsymbol a_a\cdot\boldsymbol a_b)+m_b^2m_a(a_b^2+2\boldsymbol a_a\cdot\boldsymbol a_b)=M(m_a\boldsymbol a_a+m_b\boldsymbol a_b)^2-m_a^3a_a^2-m_b^3a_b^2$ なので

$$
\sum_{a\neq b}G^2m_a^2m_bR_{ab}\simeq-\frac{11}3G^2\Big[M\Big(\sum_am_a\boldsymbol a_a\Big)^2-\sum_am_a^3a_a^2\Big],\qquad M=\sum_am_a .
$$

第 1 項は $\sum m_a\boldsymbol a_a$（Newton の運動方程式で 0）の 2 次なので，$1/\varepsilon$ の係数としては 3PN の運動方程式に効かない（対数の項は別で，§8.11）．第 2 項は世界線のずらし $\boldsymbol y_a\to\boldsymbol y_a+\boldsymbol\xi_a$，$\boldsymbol\xi_a\propto\frac{11}3\frac{G^2m_a^2}{c^6}\frac1\varepsilon\boldsymbol a_a$ で吸収できる形である（$\delta L=\sum_a(\delta L/\delta\boldsymbol y_a)\cdot\boldsymbol\xi_a$，$\delta L/\delta\boldsymbol y_a=-m_a(\boldsymbol a_a-\boldsymbol a_a^{\rm N})+\cdots$）．ずらしは $G^3$ の極 $\frac{11}{3\varepsilon}G^2\sum m_a^3\boldsymbol a_a\cdot\boldsymbol a_a^{\rm N}$ も生むので，極が最終的に消えることの確認は $G^3$ の部分を導出してからになる．調和座標の 3PN で $1/\varepsilon$ の極が世界線のずらしで吸収されることは，Living Review（arXiv:1310.1528v6）§3.1.2 の Theorem 11 として述べられている．

### 8.10 検証：試験粒子極限

$G^2m_a^2m_b$ の項は，$m_b\to0$ で「質量 $m_a$ の物体の場の中の試験粒子 $b$」のラグランジアンの $G^2$ の部分になる．$a$ が等速運動（速度 $\boldsymbol V$）のとき，これは調和座標の Schwarzschild 計量

$$
ds^2=-\frac{R-\mathcal M}{R+\mathcal M}c^2dT^2+\frac{R+\mathcal M}{R-\mathcal M}dR^2+(R+\mathcal M)^2d\Omega^2,\qquad\mathcal M=\frac{Gm_a}{c^2}
$$

を速度 $\boldsymbol V$ で Lorentz 変換したものの測地線である．(8.15) の $\{\cdots\}$ と測地線ラグランジアンの $\mathcal M^2$ の部分について，粒子 $b$ の Euler–Lagrange 式を乱数の配位で比べた（[`g2_testmass.py`](pn3_scripts/g2_testmass.py)）：

| 次数 | $a$ が静止 | $a$ が等速運動 |
|---|---|---|
| 1PN | $1.5\times10^{-16}$（大きさ $2\times10^{-2}$） | $2.4\times10^{-15}$（$0.5$） |
| 2PN | $1.0\times10^{-15}$（$1.2$） | $3.6\times10^{-15}$（$5.2$） |
| 3PN | $7.4\times10^{-14}$（$3.4$） | $1.0\times10^{-13}$（$19$） |

3PN では $\frac1\varepsilon$ を任意の定数に置き換えても結果は変わらない（$a$ が等速なら $R_{ab}$ は全微分で，$\ln r_{ab}$ の項も有限部分と合わせて全微分になる）．この確認が及ばないのは，重い側の物体の加速度・その時間微分を含む項である．それらは 2PN では §8.6 の一致で確かめられている．

### 8.11 照合：Living Review の運動方程式

Blanchet の Living Review（[arXiv:1310.1528](https://arxiv.org/abs/1310.1528)v6）の式 (339) は，調和座標の 2 体の加速度を 3.5PN まで与える．これは導出には使わず，§7 と §8 で導いたラグランジアンの検算にだけ使う．式 (339) の $G^1$ と $G^2$ の項（$c^{-6}$ まで）と突き合わせた（[`g2_eom_check.py`](pn3_scripts/g2_eom_check.py)）．

**方法**．ラグランジアンから加速度を解く（オーダー縮約する）のではなく，式 (339) の加速度を一般化された Euler–Lagrange 式に代入して 0 になることを見る．$L=L_0+GL_1+G^2L_2$，$E=\sum_n(-\frac d{dt})^n\partial L/\partial y^{(n)}=E_0+GE_1+G^2E_2$ とし，$x=1/c^2$ と書く．$E_0=-M(v)\,a$（$M=\partial^2L_0/\partial v\partial v=\sum_jx^jM_j$），$E_k=\sum_nx^nE_{k,n}$（$E$ は $L$ について線形），参照の加速度を $a=Ga_1+G^2a_2$，$a_k=\sum_mx^ma_{k,m}$ とすると，$G$ と $x$ の各次数で

$$
E_{1,N}(y,v,0,\dots)=\sum_{j+m=N}M_ja_{1,m},\qquad
\sum_{n+m=N}\frac{\partial E_{1,n}}{\partial J}\cdot\big(0,0,a_{1,m},Da_{1,m},D^2a_{1,m},\dots\big)+E_{2,N}(y,v,0,\dots)=\sum_{j+m=N}M_ja_{2,m} \tag{8.17}
$$

が成り立てばよい（$J=(y,v,a,\dot a,\dots)$，$D=v\cdot\partial_y$ は自由運動に沿った微分で，$G^1$ の解の高階微分を与える）．必要な計算は $E_{1,n}$ の値と方向微分が合わせて 10 回，$E_{2,N}$ が 3 回だけで，多項式の当てはめも入れ子の縮約も要らない．

**結果**（質量 1.3，0.7，乱数の配位）：

| 次数 | $G^1$ の残差（大きさ） | $G^2$ の残差（大きさ） |
|---|---|---|
| Newton | $6\times10^{-17}$（$0.3$） | – |
| 1PN | $4\times10^{-17}$（$0.2$） | $9\times10^{-16}$（$2$） |
| 2PN | $1\times10^{-17}$（$4\times10^{-2}$） | $1\times10^{-15}$（$0.5$） |
| 3PN | $4\times10^{-18}$（$1\times10^{-2}$） | $5\times10^{-16}$（$0.15$） |

- 3PN の $G^1$ の部分（式 (7.3)，$\dot{\boldsymbol a}$ まで含む）と $G^2$ の部分（式 (8.15)）は，両方の物体が動く一般の場合に式 (339) を再現する．§8.10 の試験粒子極限では届かなかった「重い側の加速度を含む項」も，これで $G^2$ の運動方程式に効く範囲では確かめられた．
- (8.15) の対数の項 $-2R_{ab}\ln r_{ab}$ は欠かせない．これを落とすと 3PN の $G^2$ の残差は $0.7$ になる．$R_{ab}$ は加速度について 1 次の項を含み，$\ln r_{ab}$ が掛かると全微分でなくなるので，$G^2$ の次数で運動方程式に有理式の項を与える．一方 $R_{ab}/\varepsilon$ の寄与は 0（全微分と加速度の 2 次の和だから）．式 (339) の $G^2$ の項に対数も $r_0'$ も現れないことと合う．

### 8.12 まだ無い部分

- $G^2$ の 3 体項（頂点の 3 本が別々の粒子）：$\int d^dx\,r_a^pr_b^qr_c^s$ 型の 3 点積分が必要．
- $G^3v^2$：$S_F|_{G^3}=\frac16J_3h_1^3+V_4(h_1)+\frac12S_2K^{-1}S_2$（$S_2=J_2h_1+V_3'(h_1)$ は $h_2$ のソース）．このうち $V_3'K^{-1}V_3'$ の「2 つの頂点のそれぞれに $a$ と $b$ が 1 本ずつ付く」項だけが (8.11) の型に落ちず，2 ループ型の積分になる．
- $G^4$（静的）：$m_a^4m_b$ は試験粒子極限で決まる．$m_a^3m_b^2$ が本質的に新しい．

## 9. 粒子 $b$ について 1 次の部分：1 体の計量の中の測地線

§8 は $G^2$ に限った計算だった．ここでは $G$ の全次数について，$m_b$ の 1 次の部分（$G^nm_a^nm_b$ の項）をまとめて導く．2 中心の積分は使わない．

### 9.1 命題

作用を $S[h;y_a,y_b]=S_g[h]+S_{m,a}[h]+S_{m,b}[h]$ と書く．$m_b=0$ のときの場の方程式の解（粒子 $a$ だけが作る場）を $h^{(a)}$ とすると，$\delta(S_g+S_{m,a})/\delta h=0$ が $h=h^{(a)}$ で成り立つ．$m_b\neq0$ のときの解は $h=h^{(a)}+\delta h$，$\delta h=\mathcal O(m_b)$ で，

$$
S_F=\underbrace{(S_g+S_{m,a})[h^{(a)}]}_{a\text{ だけの Fokker 作用}}+\underbrace{\frac{\delta(S_g+S_{m,a})}{\delta h}\Big|_{h^{(a)}}}_{=0}\delta h+S_{m,b}[h^{(a)}]+\mathcal O(m_b^2).
$$

したがって

$$
L\big|_{m_b\text{ の 1 次}}=-m_bc^2\sqrt{-g^{(a)}_{\mu\nu}(\boldsymbol y_b)\,v_b^\mu v_b^\nu/c^2},\qquad g^{(a)}_{\mu\nu}=\big(-\det\mathfrak g^{\cdot\cdot}\big)^{\frac1{d-1}}\mathfrak g_{\mu\nu}\Big|_{h=h^{(a)}}. \tag{9.1}
$$

$a$ の世界線は任意（運動方程式を満たさなくてよい）である．$h^{(a)}$ の中で粒子 $a$ 自身の位置での場の値が必要になる項（$S_{m,a}$ の非線形部分）は，次元正則化で 0 になる．必要なのは，任意に動く 1 個の質点の計量を $G$ のべきで求めることだけである．

### 9.2 場の方程式：作用の厳密な変分

$N_{\alpha\beta}:=\mathfrak g_{\alpha\beta}$（$\mathfrak g^{\alpha\beta}=\eta^{\alpha\beta}+h^{\alpha\beta}$ の逆行列），$c_d=\frac1{d-1}$ として

$$
\mathcal L=-\tfrac12C_{\alpha\beta\mu\nu}\,\mathfrak g^{\rho\sigma}\partial_\rho h^{\alpha\beta}\partial_\sigma h^{\mu\nu}+N_{\alpha\beta}\big(\partial_\mu h^{\alpha\nu}\partial_\nu h^{\beta\mu}-\partial_\mu h^{\alpha\mu}\partial_\nu h^{\beta\nu}\big),\qquad C_{\alpha\beta\mu\nu}=N_{\alpha\mu}N_{\beta\nu}-c_dN_{\alpha\beta}N_{\mu\nu}.
$$

$h^{\kappa\lambda}$ で変分する．使うのは $\delta\mathfrak g^{\rho\sigma}=\delta h^{\rho\sigma}$ と逆行列の変分 $\delta N_{\alpha\beta}=-N_{\alpha\kappa}N_{\lambda\beta}\delta h^{\kappa\lambda}$ である．記号を

$$
A_{\rho,\kappa}{}^{\beta}:=N_{\kappa\alpha}\partial_\rho h^{\alpha\beta},\qquad B_{\rho,\kappa\lambda}:=N_{\kappa\alpha}N_{\lambda\beta}\partial_\rho h^{\alpha\beta},\qquad t_\rho:=N_{\mu\nu}\partial_\rho h^{\mu\nu},\qquad Z_{\rho,\kappa\lambda}:=B_{\rho,\kappa\lambda}-c_dN_{\kappa\lambda}t_\rho
$$

と置く（$Z_{\sigma,\alpha\beta}=C_{\alpha\beta\mu\nu}\partial_\sigma h^{\mu\nu}$）．

- (a) $\mathfrak g^{\rho\sigma}$ の変分：$-\frac12Z_{\lambda,\alpha\beta}\,\partial_\kappa h^{\alpha\beta}$．
- (b) 第 1 項の $\partial h$ の変分（$C$ は $(\alpha\beta)\leftrightarrow(\mu\nu)$ で対称なので 2 倍）：$-C_{\alpha\beta\mu\nu}\mathfrak g^{\rho\sigma}\partial_\sigma h^{\mu\nu}\partial_\rho\delta h^{\alpha\beta}\to+\partial_\rho\big(\mathfrak g^{\rho\sigma}Z_{\sigma,\kappa\lambda}\big)$．
- (c) $C$ の変分：$\delta C=\delta N_{\alpha\mu}N_{\beta\nu}+N_{\alpha\mu}\delta N_{\beta\nu}-c_d(\delta N_{\alpha\beta}N_{\mu\nu}+N_{\alpha\beta}\delta N_{\mu\nu})$．前の 2 つ，後の 2 つはそれぞれ縮約後に等しく，$\mathfrak g^{\rho\sigma}\big[A_{\rho,\kappa}{}^{\beta}B_{\sigma,\lambda\beta}-c_dB_{\rho,\kappa\lambda}t_\sigma\big]$．
- (d) 第 2 項の $N$ の変分：$-\big(A_{\mu,\kappa}{}^{\nu}A_{\nu,\lambda}{}^{\mu}-A_{\mu,\kappa}{}^{\mu}A_{\nu,\lambda}{}^{\nu}\big)$．
- (e) 第 2 項の $\partial h$ の変分：$-2\partial_\mu A_{\lambda,\kappa}{}^{\mu}+2\partial_\lambda A_{\nu,\kappa}{}^{\nu}$．

和を $(\kappa\lambda)$ で対称化したものが

$$
\mathcal E_{\kappa\lambda}:=\frac{\delta}{\delta h^{\kappa\lambda}}\int\mathcal L
=\Big[-\tfrac12Z_{\lambda,\alpha\beta}\partial_\kappa h^{\alpha\beta}+\partial_\rho\big(\mathfrak g^{\rho\sigma}Z_{\sigma,\kappa\lambda}\big)+\mathfrak g^{\rho\sigma}\big(A_{\rho,\kappa}{}^{\beta}B_{\sigma,\lambda\beta}-c_dB_{\rho,\kappa\lambda}t_\sigma\big)
-A_{\mu,\kappa}{}^{\nu}A_{\nu,\lambda}{}^{\mu}+A_{\mu,\kappa}{}^{\mu}A_{\nu,\lambda}{}^{\nu}-2\partial_\mu A_{\lambda,\kappa}{}^{\mu}+2\partial_\lambda A_{\nu,\kappa}{}^{\nu}\Big]_{(\kappa\lambda)}. \tag{9.2}
$$

これは $h$ の全次数で厳密である．$h$ の 1 次では $Z_{\sigma,\kappa\lambda}\to\partial_\sigma h_{\kappa\lambda}-c_d\eta_{\kappa\lambda}\partial_\sigma h$，最後の 2 項は相殺して $\mathcal E^{(1)}_{\kappa\lambda}=\Box h_{\kappa\lambda}-c_d\eta_{\kappa\lambda}\Box h$（§8.2 と一致）．

**反復**．粒子の外では $\mathcal E_{\kappa\lambda}=0$．$h=h_1+h_2+\cdots$ とし，$\mathcal E$ の $G^n$ の部分から $h_n$ の線形項を除いたものを $\mathcal E^{{\rm NL}(n)}$（$h_1,\dots,h_{n-1}$ だけで書ける）とすると $\Box h_{n,\kappa\lambda}-c_d\eta_{\kappa\lambda}\Box h_n=-\mathcal E^{{\rm NL}(n)}_{\kappa\lambda}$．左辺の演算 $X_{\kappa\lambda}\mapsto X_{\kappa\lambda}-c_d\eta_{\kappa\lambda}X$ の逆は，トレース $X(1-c_d(d+1))=-\frac2{d-1}X$ から，次元によらず $Y_{\kappa\lambda}\mapsto Y_{\kappa\lambda}-\frac12\eta_{\kappa\lambda}Y$ である．よって

$$
h_{n,\kappa\lambda}=-\Box^{-1}_{\rm sym}\Big[\mathcal E^{{\rm NL}(n)}_{\kappa\lambda}-\tfrac12\eta_{\kappa\lambda}\,\eta^{\alpha\beta}\mathcal E^{{\rm NL}(n)}_{\alpha\beta}\Big],\qquad\Box^{-1}_{\rm sym}=\sum_{k\ge0}\frac1{c^{2k}}\partial_t^{2k}\Delta^{-k-1}. \tag{9.3}
$$

$N_{\alpha\beta}=\eta_{\alpha\beta}-h_{\alpha\beta}+h_{\alpha\gamma}h^\gamma{}_\beta-\cdots$ も $G$ のべきで展開しておけば，(9.2) を次数ごとに評価するだけで 3 点・4 点…の頂点がすべて自動的に入る．

### 9.3 1 中心の関数の代数

$h_1$ は (8.6)（$d$ 次元では (8.13)）で，$\boldsymbol\rho=\boldsymbol x-\boldsymbol y_a$ として $\rho^Mr^{\gamma}$ の和である．(9.2)，(9.3) に必要な演算はこの形を保つ：

$$
\partial_{x^i}\big(\rho^Mr^\gamma\big)=M_i\rho^{M-e_i}r^\gamma+\gamma\rho^{M+e_i}r^{\gamma-2},\qquad
\partial_t\big(c(t)\,\rho^Mr^\gamma\big)=\dot c\,\rho^Mr^\gamma-c\,v_a^i\partial_{x^i}\big(\rho^Mr^\gamma\big),
$$

積は指数の和．Poisson 方程式の解は次のように求める．$\Delta r^\lambda=\lambda(\lambda+d-2)r^{\lambda-2}$，$\nabla\rho^M\cdot\nabla r^\lambda=\lambda|M|\rho^Mr^{\lambda-2}$，$\Delta\rho^M=\sum_iM_i(M_i-1)\rho^{M-2e_i}$ から

$$
\Delta\big(\rho^Mr^\lambda\big)=\lambda\big(\lambda+d-2+2|M|\big)\rho^Mr^{\lambda-2}+\sum_iM_i(M_i-1)\rho^{M-2e_i}r^\lambda,
$$

$$
\Delta^{-1}\big(\rho^Mr^{\lambda-2}\big)=\frac{\rho^Mr^\lambda-\sum_iM_i(M_i-1)\,\Delta^{-1}\big(\rho^{M-2e_i}r^\lambda\big)}{\lambda\,(\lambda+d-2+2|M|)}. \tag{9.4}
$$

右辺の $\Delta^{-1}$ は $|M|$ が 2 小さいので漸化式は有限回で終わる．斉次解は加えない（べき関数の解は，$d$ 次元の Poisson 積分の解析接続と一致する）．分母が $\varepsilon\to0$ で 0 になるのは，右辺が Laplace 方程式の斉次解（$r^0\rho^{L}$ 型，または $r^{2-d-2\ell}\rho^{L}$ 型）と共鳴する場合で，これが極の出どころである．係数は粒子 $a$ の速度・加速度・…の多項式で，$\varepsilon$ については打ち切った Laurent 級数で持つ．ここには $\Gamma$ 関数は現れず，すべて有理数の計算である．

実装：[`onebody.py`](pn3_scripts/onebody.py)（計量），[`onebody_eval.py`](pn3_scripts/onebody_eval.py)（(9.1) の評価）．

### 9.4 例：静的な 2 次の場を手で計算する

$d=3$，$Gm_a=c=1$．$h_1$ は $h^{00}=h=-4/r$ だけ（$h_{00}=h$，トレース $-h$）．$N_{00}=-(1+h)$，$N_{ij}=\delta_{ij}$ で，0 でない量は

$$
A_{k,0}{}^0=-(1+h)\partial_kh,\quad B_{k,00}=(1+h)^2\partial_kh,\quad t_k=-(1+h)\partial_kh,\quad Z_{k,00}=(1-c_d)(1+h)^2\partial_kh,\quad Z_{k,ij}=c_d\delta_{ij}(1+h)\partial_kh .
$$

(9.2) に入れる（静的なので微分の添字は空間だけ，$A_{0,\cdot}{}^{\cdot}=0$）：

$$
\mathcal E_{00}=(1-c_d)\big[\partial_k\big((1+h)^2\partial_kh\big)-(1+h)^3(\partial h)^2\big],\qquad
\mathcal E_{ij}=-\tfrac12(1-c_d)(1+h)^2\partial_ih\partial_jh+c_d\delta_{ij}\partial_k\big((1+h)\partial_kh\big).
$$

$h$ の 2 次を取り，粒子の外で $\Delta h=0$，$c_d=\frac12$ を使うと

$$
\mathcal E^{(2)}_{00}=\tfrac12(\partial h)^2,\qquad\mathcal E^{(2)}_{ij}=-\tfrac14\partial_ih\partial_jh+\tfrac12\delta_{ij}(\partial h)^2,\qquad\eta^{\alpha\beta}\mathcal E^{(2)}_{\alpha\beta}=-\tfrac12(\partial h)^2+\big(-\tfrac14+\tfrac32\big)(\partial h)^2=\tfrac34(\partial h)^2 .
$$

(9.3) の括弧は $\frac78(\partial h)^2$（00 成分），$-\frac14\partial_ih\partial_jh+\frac18\delta_{ij}(\partial h)^2$（$ij$ 成分）．$\partial_ih=4n_i/r^2$ を入れると

$$
\Delta h_{2,00}=-\frac{14}{r^4},\qquad\Delta h_{2,ij}=\frac{4n_in_j}{r^4}-\frac{2\delta_{ij}}{r^4}.
$$

(9.4) で $\Delta^{-1}r^{-4}=\frac{r^{-2}}{(-2)(-1)}=\frac1{2r^2}$，$\Delta^{-1}(\rho_i\rho_jr^{-6})=\frac{\rho_i\rho_jr^{-4}-2\delta_{ij}\Delta^{-1}r^{-4}}{(-4)(-4+1+4)}=-\frac{n_in_j-\delta_{ij}}{4r^2}$．したがって

$$
h_2^{00}=-\frac7{r^2},\qquad h_2^{ij}=-\frac{n_in_j-\delta_{ij}}{r^2}-\frac{\delta_{ij}}{r^2}=-\frac{n_in_j}{r^2}.
$$

これは [`2pn_derivation.md`](2pn_derivation.md) のポテンシャルで書いた $h^{00}+h^{ii}=-4V-8V^2$，$h^{ij}=-4(\hat W_{ij}-\frac12\delta_{ij}\hat W)$ に $V=1/r$，$\hat W_{ij}=(n_in_j-\delta_{ij})/(4r^2)$ を入れたものと一致する（$h_2^{00}+h_2^{ii}=-8/r^2$）．

### 9.5 余分な次元の成分

$h_1$ は余分な $d-3$ 次元の方向に成分をもたないが，$h_2$ 以降はもつ（たとえば $\mathcal E_{ij}\ni\partial_ih\partial_jh$ の $i,j$ が余分な方向）．§8.7 (iii) のように 1 成分で代表させることはできない．そこで次のようにする．

- 余分な方向を $K$ 個だけ陽に成分として持つ（空間の添字は $3+K$ 個を走る）．粒子の位置・速度などはこれらの方向に成分をもたない．
- 解析的な式（(8.13) の $c_k$，(9.4) の分母の $d$，$c_d$，$r$ の指数）では $d=3+\varepsilon$ のままにする．$r$ は $d$ 次元の動径で，$\sum_{i\le3+K}\rho_i^2=r^2$ は使わない．
- 最後に $\boldsymbol x=\boldsymbol y_b$（余分な方向の座標は 0）で評価する．結果は $K$ の多項式になるので，$K=0,1,2,\dots$ の値から Newton の前進差分 $f(K)=\sum_j\binom Kj\Delta^jf(0)$ で多項式を決め，$K=d-3=\varepsilon$ に接続する．

理由：真の $d$ 次元の計算で余分な方向が効くのは，余分な添字についての和（トレース）を通してだけで，$O(d-3)$ 不変性から，その和は余分な次元の数の多項式になる．陽に $K$ 成分を持った計算は同じ多項式の $K$ での値を与える．簡単な例：$\sum_{i\le3+K}\partial_i^2r^\lambda=\lambda(3+K)r^{\lambda-2}+\lambda(\lambda-2)\big(\sum_i\rho_i^2\big)r^{\lambda-4}$ は，評価点で $\lambda(\lambda+1+K)r^{\lambda-2}$ となり，$K\to\varepsilon$ で正しい $\lambda(\lambda+d-2)r^{\lambda-2}$ になる．

$\binom\varepsilon j=\frac{(-1)^{j-1}}j\varepsilon+\mathcal O(\varepsilon^2)$（$j\ge1$）なので，$\varepsilon^{-1}$ の係数 $f_{-1}(K)$ と $\varepsilon^0$ の係数 $f_0(K)$ から，接続後の有限部分は

$$
f_0(0)+\sum_{j\ge1}\frac{(-1)^{j-1}}j\,\Delta^jf_{-1}(0) \tag{9.5}
$$

（2 重極がない場合）．多項式の次数は $G^2$ で 3，$G^3$ で 5 だった．

**例：$G^3$ の静的な項**（2PN の次数，$\boldsymbol x=\boldsymbol y_b$ での $L_b/m_b$ の $G^3m_a^3/r^3$ の係数）．$K=0,\dots,8$ で計算すると

$$
f_0(0)=\frac{114}{35},\qquad\Delta^jf_{-1}(0)=0,\ -\frac{365}{168},\ \frac{10729}{420},\ \frac{1955}{28},\ 56,\ \frac{102}7,\ 0,\ 0,\ 0\quad(j=0,\dots,8),
$$

(9.5) は $\frac{114}{35}-\frac{365}{168}-\frac{10729}{840}+\frac{1955}{84}-14+\frac{102}{35}=\frac12$．調和座標の Schwarzschild 解 $g_{00}=-\frac{r-\mathcal M}{r+\mathcal M}$ から出る値（$-\sqrt{(1-u)/(1+u)}$ の $u^3$ の係数 $+\frac12$）と一致する．$K=0$ のままでは $\frac{114}{35}$ で，余分な次元の寄与が有限部分に効いている．静的な $h_3$ の源が Laplace 方程式の $\ell=2$ の減衰解 $\partial_{ij}r^{2-d}$ と共鳴し（(9.4) の分母が $\mathcal O(\varepsilon)$），その係数が $d=3$ でちょうど 0 になるという構造のためである．

### 9.6 $G^1$，$G^2$ での確認

(9.1) を $K=0,\dots,3$ で計算して接続し，既に得ている部分と比べた（[`onebody_check.py`](pn3_scripts/onebody_check.py)．比べるのは 2 粒子それぞれについての一般化された Euler–Lagrange 式，乱数の配位）．

| 部分 | 比べる相手 | 差（大きさ） |
|---|---|---|
| $G^1$，Newton・1PN・2PN | (7.3) | $0$，$2\times10^{-15}$（8），$1\times10^{-14}$（41） |
| $G^2$，1PN・2PN | §8 | $0$，$8\times10^{-16}$（0.6） |
| $G^2$，3PN（有限部分と $-2R\ln r$） | (8.15) | $2\times10^{-14}$（35） |
| $G^2$，3PN の極の留数（全微分を除いた $c_1,c_2,c_3$） | (8.16) | ともに $-\frac{11}3,-\frac{22}3,0$ |

§8 は「3 点頂点に線形場を 3 本入れて 2 中心の積分をする」計算，本節は「1 体の 2 次の場を作って $b$ の位置で評価する」計算で，共通なのは作用 (1.1) と線形場だけである．3PN の $G^2$ の部分（次元正則化の有限部分を含む）が 2 通りの導出で一致した．

### 9.7 $G^3$：$m_a^3m_b$ の部分

(9.2)–(9.4) を $G^3$ まで反復し，$K=0,\dots,5$ で (9.1) を評価して $K\to\varepsilon$ に接続した（$G^3$ では $K$ の 5 次多項式．§9.5）．$\boldsymbol n=\boldsymbol n_{ab}$，$r=r_{ab}$ として

$$
L^{(4)}\big|_{G^3m_a^3m_b}=\frac{G^3m_a^3m_b}{2r^3},
$$

$$
L^{(6)}\big|_{G^3m_a^3m_b}=G_{\rm N}^3m_a^3m_b\Big\{F^{(3)}_{ab}+R^{(3)}_{ab}\Big[\frac1\varepsilon-3\ln\frac{r\,\bar q^{1/2}}{\ell_0}\Big]\Big\},\qquad R^{(3)}_{ab}=\frac{11}3\,\frac{(n a_a)}{r^2}, \tag{9.6}
$$

$$
F^{(3)}_{ab}=\frac1{r^3}\Big[\frac32v_a^2-3(v_av_b)+\frac54v_b^2+\frac34(nv_a)^2-3(nv_a)(nv_b)+\frac32(nv_b)^2\Big]+\frac{347}{36}\,\frac{(na_a)}{r^2}. \tag{9.7}
$$

（係数 3 は $(G\tilde k\,r^{-\varepsilon})^3$ から．(8.14) と同じ変形．）成分表示の結果（[`onebody_data.py`](pn3_scripts/onebody_data.py)，204 項）を上の 7 個の不変量で表したもので，乱数点での残差は $5\times10^{-13}$．2PN の静的な項は極をもたない．3PN は粒子 $a$（質量の 3 乗で入る側）の加速度に比例する極をもつ．

**検証：試験粒子極限**（[`onebody_testmass.py`](pn3_scripts/onebody_testmass.py)）．$a$ が等速運動のとき，(9.1) は調和座標の Schwarzschild 計量を Lorentz 変換したものの測地線ラグランジアンでなければならない．$\mathcal M^3$ の部分は $g_{00}\ni2\mathcal M^3/R^3$，$g_{ij}\ni2\mathcal M^3n_in_j/R^3$ から出る．粒子 $b$ の Euler–Lagrange 式の差：

| 次数 | $a$ が静止 | $a$ が等速運動 |
|---|---|---|
| $G^3$，2PN | $6\times10^{-16}$（大きさ $6\times10^{-3}$） | $4\times10^{-15}$（$0.09$） |
| $G^3$，3PN | $7\times10^{-15}$（$0.4$） | $6\times10^{-13}$（$9$） |

$a$ が等速なら (9.6) の極は消えるので，この比較は (9.7) の速度依存の 6 項を確かめている．$(na_a)$ の項はこの比較では確かめられない．

### 9.8 極の相殺

§8.9 で，$G^2$ の極のうち $\frac{11}{3\varepsilon}G^2\sum_am_a^3a_a^2$ は世界線のずらしで消せる形だと述べた．ずらしを $\boldsymbol\xi_a=\kappa_a\boldsymbol a_a$ とすると，Newton のラグランジアンの変分 $\delta L/\delta\boldsymbol y_a=-m_a(\boldsymbol a_a-\boldsymbol a_a^{\rm N})$ から

$$
\delta L=\sum_a\frac{\delta L}{\delta\boldsymbol y_a}\cdot\boldsymbol\xi_a=-\sum_a\kappa_am_aa_a^2+\sum_a\kappa_am_a\,\boldsymbol a_a\cdot\boldsymbol a_a^{\rm N},\qquad\boldsymbol a_a^{\rm N}=-\sum_{b\neq a}\frac{Gm_b}{r_{ab}^2}\boldsymbol n_{ab}.
$$

第 1 項で $G^2$ の極を消すには $\kappa_a=\frac{11}{3\varepsilon}\frac{G^2m_a^2}{c^6}$．すると第 2 項は

$$
-\frac{11}{3\varepsilon}\sum_a\sum_{b\neq a}\frac{G^3m_a^3m_b}{c^6}\,\frac{(n_{ab}a_a)}{r_{ab}^2}
$$

となり，(9.6) の極 $+\frac{11}{3\varepsilon}G^3m_a^3m_b(n_{ab}a_a)/r_{ab}^2$ とちょうど打ち消す．$G^2$ の計算（§8）で決まったずらしが，独立に計算した $G^3$ の $m_a^3m_b$ の部分の極を消している．残る極は，$G^2$ の $-\frac{11}{3\varepsilon}G^2M(\sum_am_a\boldsymbol a_a)^2$（加速度の和の 2 次）と，まだ計算していない部分（$G^3$ の $m_a^2m_b^2$，$G^4$）のものである．

### 9.9 $G^4$：$m_a^4m_b$ の部分

3PN で必要なのは静的な項（$G^4m_a^4m_b/(c^6r^4)$）だけである．両方の粒子を静止させれば速度・加速度の変数が要らないので，同じ計算を $K=0,\dots,8$ まで行える（[`onebody_static.py`](pn3_scripts/onebody_static.py)）．各次数で，$K$ についての多項式の次数と，$K\to\varepsilon$ に接続した値は

| 項 | $\varepsilon^{-1}$ の係数の次数 | $\varepsilon^0$ の係数の次数 | 接続後の有限部分 | 極 |
|---|---|---|---|---|
| $Gm_am_b/r$ | – | 0 | $1$ | なし |
| $G^2m_a^2m_b/r^2$ | – | 3 | $-\frac12$ | なし |
| $G^3m_a^3m_b/r^3$ | 5 | 5 | $\frac12$ | なし |
| $G^4m_a^4m_b/r^4$ | 7 | 8 以上 | $-\frac38$ | なし |

（$\varepsilon^0$ の係数の $K$ 依存は，接続後は $\mathcal O(\varepsilon)$ にしか効かないので，$G^4$ で次数が確定していなくてもよい．効くのは $\varepsilon^{-1}$ の係数の差分 (9.5) で，こちらは $K\le8$ で確定している．）したがって

$$
L^{(6)}\big|_{G^4m_a^4m_b}=-\frac{3G^4m_a^4m_b}{8r^4}. \tag{9.8}
$$

4 つの値は，調和座標の Schwarzschild 解から出る $-c^2\sqrt{(1-u)/(1+u)}=-c^2\big(1-u+\frac{u^2}2-\frac{u^3}2+\frac{3u^4}8-\cdots\big)$（$u=Gm_a/c^2r$）の係数と一致する．次元正則化で反復して作った 1 体の計量は，この次数まで（静的な部分については）通常の調和座標の Schwarzschild 解と同じ結果を与える．

## 10. 準備：2 ループ型の積分

$G^3$ の $m_a^2m_b^2$ の部分のうち，$V_3'(h_a,h_b)K^{-1}V_3'(h_a,h_b)$（2 つの頂点のそれぞれに $a$ と $b$ のポテンシャルが 1 本ずつ付き，頂点どうしが伝播関数で結ばれる項）は，位置空間で

$$
\int\!\!\int d^dx\,d^dx'\;r_a^{\alpha_1}(x)\,r_b^{\alpha_2}(x)\,|\boldsymbol x-\boldsymbol x'|^{\alpha_5}\,r_a^{\alpha_3}(x')\,r_b^{\alpha_4}(x')\quad(\text{と，その微分})
$$

の形で，§8 の 2 中心積分にも §9 の 1 中心の代数にも落ちない．ここではその計算の道具だけを用意する（まだ $m_a^2m_b^2$ の計算には使っていない）．

**運動量空間**．$\int d^dx\,e^{-ik\cdot x}r^\alpha=f(\alpha)k^{-\alpha-d}$（§8.5）なので，指数 $\alpha$ の線は運動量空間で $k^{-2\lambda}$，$\lambda=\frac{\alpha+d}2$ になる．ポテンシャル $r^{2k-1-\varepsilon}$ では $\lambda=k+1$，伝播関数 $r^{2j+2-d}$ では $\lambda=j+1$ で，**指数はすべて整数**になる．2 粒子の位置の差に共役な運動量を $p$ として，必要なのは

$$
K(a_1,\dots,a_5)=\int\!\!\int\frac{d^dk\,d^dq}{\pi^d}\frac1{(k^2)^{a_1}(q^2)^{a_2}((k-p)^2)^{a_3}((q-p)^2)^{a_4}((k-q)^2)^{a_5}}=C(a;d)\,(p^2)^{d-\sum a} \tag{10.1}
$$

（微分は分子の運動量の多項式になり，$k^2,q^2,k\cdot p,q\cdot p,k\cdot q$ は 5 個の分母で書けるので，負の指数を許した同じ形に帰着する）．

**1 ループ**．$\int\frac{d^dk}{\pi^{d/2}}\frac1{(k^2)^\alpha((k-p)^2)^\beta}=G(\alpha,\beta)(p^2)^{d/2-\alpha-\beta}$，

$$
G(\alpha,\beta)=\frac{\Gamma(\frac d2-\alpha)\Gamma(\frac d2-\beta)\Gamma(\alpha+\beta-\frac d2)}{\Gamma(\alpha)\Gamma(\beta)\Gamma(d-\alpha-\beta)} .
$$

これは (8.12) を運動量空間で読んだものである．$\alpha$ か $\beta$ が 0 以下の整数なら 0（尺度のない積分）．

**指数が 0 の場合**．線が 1 本欠けると 1 ループの入れ子になる：

$$
\begin{aligned}
&a_5=0:\ K=G(a_1,a_3)G(a_2,a_4),\qquad a_1=0:\ K=G(a_3,a_5)\,G(a_2,a_3+a_4+a_5-\tfrac d2),\\
&a_3=0:\ K=G(a_1,a_5)\,G(a_1+a_2+a_5-\tfrac d2,a_4),\qquad a_2=0,\ a_4=0:\ \text{上の 2 式で }k\leftrightarrow q .
\end{aligned}
$$

（たとえば $a_1=0$：$k$ 積分 $\int\frac{d^dk}{((k-p)^2)^{a_3}((k-q)^2)^{a_5}}=G(a_3,a_5)((p-q)^2)^{d/2-a_3-a_5}$ を先に行うと，$q$ 積分の第 4 の線の指数が $a_3+a_4+a_5-\frac d2$ に変わる．）

**三角則**．$\int d^dk\,\partial_{k^\mu}[(k-q)^\mu f]=0$（$f$ は被積分関数）．$\partial_\mu(k-q)^\mu=d$，また

$$
(k-q)\cdot\partial_k\frac1{(k^2)^{a_1}}=-a_1\frac{2k\cdot(k-q)}{(k^2)^{a_1+1}},\qquad2k\cdot(k-q)=k^2+(k-q)^2-q^2,
$$

$$
2(k-p)\cdot(k-q)=(k-p)^2+(k-q)^2-(q-p)^2,\qquad(k-q)\cdot\partial_k\frac1{((k-q)^2)^{a_5}}=-\frac{2a_5}{((k-q)^2)^{a_5}}
$$

から，指数を 1 上げる・下げる操作を $\boldsymbol i^\pm$ と書いて

$$
(d-a_1-a_3-2a_5)\,K=a_1\,\boldsymbol1^+(\boldsymbol5^--\boldsymbol2^-)K+a_3\,\boldsymbol3^+(\boldsymbol5^--\boldsymbol4^-)K . \tag{10.2}
$$

右辺では $a_5$，$a_2$，$a_4$ のどれかが 1 下がるので，繰り返すと「指数が 0 の場合」に行き着く．$q$ のループについても同じ式（$1\leftrightarrow2$，$3\leftrightarrow4$）が成り立つ．

**中央の線が分子の場合**（$a_5<0$）．$((k-q)^2)^n=(k^2+q^2-2k\cdot q)^n$ と展開し，$k$ 積分にテンソル型の 1 ループ公式

$$
\int\frac{d^dk}{\pi^{d/2}}\frac{k^{\mu_1}\cdots k^{\mu_s}}{(k^2)^\alpha((k-p)^2)^\beta}=(p^2)^{\frac d2-\alpha-\beta}\sum_{r}G(\alpha,\beta;s,r)\,(p^2)^r\big\{[\delta]^r[p]^{s-2r}\big\}^{\mu_1\cdots\mu_s},\quad
G(\alpha,\beta;s,r)=\frac{\Gamma(\alpha+\beta-r-\frac d2)\Gamma(\frac d2-\alpha+s-r)\Gamma(\frac d2-\beta+r)}{2^r\,\Gamma(\alpha)\Gamma(\beta)\Gamma(d-\alpha-\beta+s)}
$$

を使う（$\{\cdots\}$ は対称化した和）．$q^{\mu_1}\cdots q^{\mu_s}$ と縮約すると $\{[\delta]^r[p]^{s-2r}\}\to\frac{s!}{2^rr!(s-2r)!}(q^2)^r(q\cdot p)^{s-2r}$ で，残りは $q$ のスカラー積分になる．

**確認**（[`kite.py`](pn3_scripts/kite.py)，$d=3.7$ で数値評価）：

- テンソル公式：$s=1$ は $\frac12[G(\alpha-1,\beta)+G(\alpha,\beta)-G(\alpha,\beta-1)]$，$s=2$ はトレース $=G(\alpha-1,\beta)$ と $p_\mu p_\nu$ との縮約，の 3 つの関係を満たす（差 $<10^{-120}$）．
- (10.2) を $k$ のループで使った値と $q$ のループで使った値，および対称性 $(1\leftrightarrow2,3\leftrightarrow4)$，$(1\leftrightarrow3,2\leftrightarrow4)$ で移した値が一致する（$K(1,1,1,1,1)$，$K(2,1,1,1,1)$，$K(1,2,1,1,2)$，$K(2,1,1,2,1)$ など）．
- $a_5=0$ で (10.2) を使うと $a_5=-1$ の積分が現れる．分子の公式で計算した値が (10.2) を満たす．

**物理的な積分での確認：2PN の静的な 2 ループ積分**（[`kite_check_2pn.py`](pn3_scripts/kite_check_2pn.py)）．[`fokker_2pn.md`](fokker_2pn.md) §6 の $T_{\rm NC}=-\frac1{4\pi G}\int\partial_iV\partial_jV\,\Delta^{-1}[\partial_iV\partial_jV]$ の 2 体部分は

$$
\mathcal J(ab|ab)=\int d^3x\,\partial_i\frac1{r_a}\partial_j\frac1{r_b}\,\Delta^{-1}\Big[\partial_i\frac1{r_a}\partial_j\frac1{r_b}\Big],\qquad
\mathcal J(ab|ba)=\int d^3x\,\partial_i\frac1{r_a}\partial_j\frac1{r_b}\,\Delta^{-1}\Big[\partial_i\frac1{r_b}\partial_j\frac1{r_a}\Big]
$$

で決まり，以前は Fock 関数 $g=\ln(r_a+r_b+r_{ab})$ を使って $-4\pi/r^3$，$-2\pi/r^3$ と求めた．同じ量を運動量空間で計算する．$\tilde k\,r^{2-d}\leftrightarrow4\pi/k^2$，$\partial_i\leftrightarrow ik_i$，$\Delta^{-1}\leftrightarrow-1/l^2$．頂点 $x$ に入る運動量を $k$（$a$ から），$q_1$（$b$ から），頂点 $x'$ に入る運動量を $k'$，$q'$ とすると，$x,x'$ の積分から $l=-(k+q_1)$，$k'+q'=l$．$p:=k+k'$ が $\boldsymbol y_a-\boldsymbol y_b$ に共役になる．$q:=-q_1$ と置くと分母は (10.1) の 5 個

$$
D_1=k^2,\quad D_2=q^2,\quad D_3=k'^2=(k-p)^2,\quad D_4=q'^2=(q-p)^2,\quad D_5=l^2=(k-q)^2
$$

で，分子は

$$
(ab|ab):\ (k\cdot k')(q_1\cdot q')=\tfrac14(p^2-D_1-D_3)(p^2-D_2-D_4),\qquad
(ab|ba):\ (k\cdot q')(q_1\cdot k')=\tfrac14(D_2+D_3-D_5-p^2)(D_1+D_4-D_5-p^2)
$$

（$k\cdot p=\frac12(D_1+p^2-D_3)$，$q\cdot p=\frac12(D_2+p^2-D_4)$，$k\cdot q=\frac12(D_1+D_2-D_5)$ を使った）．各項は指数を 1 つか 2 つ下げた $K$ で，すべて $(p^2)^{d-3}$ に比例する．$\int\frac{d^dp}{(2\pi)^d}e^{ip\cdot x}p^{-2\mu}=r^{2\mu-d}/f(2\mu-d)$ で位置空間に戻すと

$$
\mathcal J=-\frac{(4\pi)^4}{(4\pi)^d}\Big[\sum c\,K(a)\Big]\frac{r^{6-3d}}{f(6-3d)} .
$$

$d\to3$ で $[\cdots]$ は $1/\varepsilon$ の極をもち，$1/f(6-3d)\propto1/\Gamma(3-d)$ の零点と掛かって有限になる．$d=3+10^{-30}$ での値：

| | 運動量空間の還元 | 3 次元の値 | 差 |
|---|---|---|---|
| $\mathcal J(ab|ab)\,r^3$ | $-12.566370614359172953850573533\ldots$ | $-4\pi$ | $\sim10^{-29}$ |
| $\mathcal J(ab|ba)\,r^3$ | $-6.2831853071795864769252867665\ldots$ | $-2\pi$ | $\sim10^{-29}$ |

（差は $\varepsilon$ の 1 次の項．）2PN の $G^3m_a^2m_b^2$ の静的な項に入る 2 ループ積分が，Fock 関数を使わない別の経路で再現された．

## 11. 運動量空間での計算系と，$G^2$ の 3 つ目の導出

$G^3$ の $m_a^2m_b^2$ の部分は，2 個の $a$ のポテンシャルと 2 個の $b$ のポテンシャルが 3 点・4 点頂点と伝播関数でつながる図の和で，§10 の $K$ に帰着する．その被積分関数を作るために，添字を成分で持たず，ベクトルの内積だけで式を持つ計算系を作った（[`feyn.py`](pn3_scripts/feyn.py)）．成分を使わないので，余分な次元の扱い（§8.7 (iii)，§9.5）は不要で，$d$ への依存は $c_d$ と $\Gamma$ 関数だけに現れる．

**規則**（$c=1$）．

- ポテンシャル：(8.6) を $u_j:=\Delta^{-j}u_0$，$u_0=\tilde k\,r^{2-d}$ で書くと $h_P^{\mu\nu}=-4Gm_P\sum_j\partial_t^{2j}[S^{\mu\nu}u_j(\boldsymbol x-\boldsymbol y_P)]$，$S^{\mu\nu}=\gamma U^\mu U^\nu$，$U=(1,\boldsymbol v)$．Fourier 変換は $u_0\leftrightarrow4\pi/k^2$（$\tilde k$ はちょうどこの規格化を与える），したがって $u_j\leftrightarrow4\pi(-1)^j/k^{2j+2}$．$d$ に依存する係数は現れない．
- 微分：$\partial_i\to ik_i$．時間微分は固定した $\boldsymbol x$ で取るので，$S(t)e^{-i\boldsymbol k\cdot\boldsymbol y(t)}$ に作用する微分 $D_t$ として $D_te^{-i\boldsymbol k\cdot\boldsymbol y}=-i(\boldsymbol k\cdot\boldsymbol v)e^{-i\boldsymbol k\cdot\boldsymbol y}$，$D_t\boldsymbol v=\boldsymbol a$．たとえば $D_t^2\big[e^{-i\boldsymbol k\cdot\boldsymbol y}\big]=\big[-(\boldsymbol k\cdot\boldsymbol v)^2-i(\boldsymbol k\cdot\boldsymbol a)\big]e^{-i\boldsymbol k\cdot\boldsymbol y}$．
- テンソル：場は $X^\mu Y^\nu$（$X,Y$ は $U=(1,\boldsymbol v)$，$\dot U=(0,\boldsymbol a)$ など）の和で持ち，縮約は Minkowski 内積 $X\cdot Y=-X^0Y^0+\boldsymbol X\cdot\boldsymbol Y$ になる．微分との縮約は $X^\rho\partial_\rho=X^0D_t+i\boldsymbol k\cdot\boldsymbol X$，$\partial_\rho\cdots\partial^\rho=-D_tD_t'-\boldsymbol k\cdot\boldsymbol k'$．
- 3 点頂点 (8.8)：微分の付かない因子 $A=X_AY_A$，微分の付く因子 $B=X_BY_B$，$C=X_CY_C$ に対して，6 つの項は

$$
\begin{aligned}
&-\tfrac12(X_A\!\cdot\!\partial_B)(Y_A\!\cdot\!\partial_C)(X_B\!\cdot\!X_C)(Y_B\!\cdot\!Y_C)+\tfrac{c_d}2(X_A\!\cdot\!\partial_B)(Y_A\!\cdot\!\partial_C)(X_B\!\cdot\!Y_B)(X_C\!\cdot\!Y_C)\\
&+(\partial_B\!\cdot\!\partial_C)\big[(X_A\!\cdot\!X_B)(Y_A\!\cdot\!X_C)(Y_B\!\cdot\!Y_C)-c_d(X_A\!\cdot\!X_B)(Y_A\!\cdot\!Y_B)(X_C\!\cdot\!Y_C)\big]\\
&-(X_A\!\cdot\!X_B)(Y_A\!\cdot\!X_C)\big[(Y_C\!\cdot\!\partial_B)(Y_B\!\cdot\!\partial_C)-(Y_B\!\cdot\!\partial_B)(Y_C\!\cdot\!\partial_C)\big]
\end{aligned}
$$

  （各テンソルの $X\leftrightarrow Y$ について対称化する）．
- PN の次数は速度の数で数える（$\boldsymbol v$ が 1，$\boldsymbol a$ が 2．時間微分 1 回は $D_t$ の規則から自動的に 1 だけ上がる）．
- 1 ループの積分は §10 のテンソル公式，位置空間への戻しは $\int\frac{d^dp}{(2\pi)^d}e^{-ip\cdot d}(p^2)^{-\mu}=r^{2\mu-d}/f(2\mu-d)$ と $p_j\to i\partial/\partial d_j$．

**$G^2$ での確認**（[`feyn_g2.py`](pn3_scripts/feyn_g2.py)）．2 個の $a$ のポテンシャル（運動量 $k$，$k'$）と 1 個の $b$ のポテンシャル（$q$）を 3 点頂点に入れると，$x$ 積分から $k+k'+q=0$．$p:=k+k'$ が $\boldsymbol y_a-\boldsymbol y_b$ に共役で，$k$ についての 1 ループ積分になる．質点側の 2 次の項は

$$
L_b^{(2)}=-m_b\Big[\frac{\gamma_b}2Q_2-\frac{\gamma_b^3}8Q_1^2\Big],\quad Q_1=h_{UU}-c_d\,u\,t_1,\quad Q_2=-\Big[(hh)_{UU}-c_dt_1h_{UU}+u\Big(-\frac{c_d}2t_2+\frac{c_d^2}2t_1^2\Big)\Big]
$$

（$u=U_b\cdot U_b=-1/\gamma_b^2$，$h_{UU}=h_{\mu\nu}U_b^\mu U_b^\nu$，$t_1=\eta_{\mu\nu}h^{\mu\nu}$，$t_2=h_{\mu\nu}h^{\mu\nu}$．$g_{\mu\nu}=(-\det)^{c_d}N_{\mu\nu}$，$(-\det)^{c_d}=1+c_dt_1-\frac{c_d}2t_2+\frac{c_d^2}2t_1^2$，$N=\eta-h+hh$ から）．

| | 結果 |
|---|---|
| 1PN | $-1/(2r^2)$ |
| 2PN，質点側の部分（乱数点での値） | 位置空間の計算（`g2.py`）と 15 桁一致 |
| 2PN，3 点頂点の部分（同） | 同上 |
| 2PN，合計の Euler–Lagrange 式 | §8 との差 $1\times10^{-13}$（大きさ 77） |

$G^2$ は，2 中心の位置空間積分（§8），1 体の計量（§9），運動量空間（本節）の 3 通りで一致した．

（途中の誤り：時間微分の PN の重みを，速度の重みと $\partial_t$ の明示的な重みの両方で数えていた．部分ごとに位置空間の値と比べて特定した．）

## 12. $G^3$ の $m_a^2m_b^2$：図の分類と静的な項

### 12.1 分類

§8.1 と同じ展開を $G^3$ まで行う．$S=-\frac12hKh+J_1h+\frac12J_2hh+\frac16J_3hhh+V_3(h)+V_4(h)$，$Kh_2=J_2h_1+V_3'(h_1)=:S_2$ として，$G^3$ の項は

$$
-h_1Kh_3+J_1h_3=0,\qquad-\tfrac12h_2Kh_2+\big(J_2h_1+V_3'(h_1)\big)h_2=\tfrac12h_2Kh_2,
$$

$$
S_F\big|_{G^3}=\tfrac16J_3h_1^3+V_4(h_1)+\tfrac12S_2K^{-1}S_2 . \tag{12.1}
$$

$S_2$ を，場の部分 $\frac1{32\pi G}\mathcal E$（$\mathcal E_{\kappa\lambda}=\delta\int\mathcal L_3/\delta h^{\kappa\lambda}$）と質点の部分 $M_{\kappa\lambda}=\sum_Pm_P\,\partial L_P^{(2)}/\partial h^{\kappa\lambda}\,\delta_P$ に分け，$\mathfrak S:=\mathcal E+32\pi GM$ と置く．(9.3) と同じ規格化で $h_2=-\Box^{-1}{\rm TR}\,\mathfrak S$（${\rm TR}X=X-\frac12\eta\,{\rm tr}X$）なので

$$
\tfrac12S_2K^{-1}S_2=-\frac1{64\pi G}\int\mathfrak S_{\kappa\lambda}\,\Box^{-1}\,{\rm TR}(\mathfrak S)^{\kappa\lambda}=:-\frac1{64\pi G}(\mathfrak S,\mathfrak S).
$$

$\mathcal E=\mathcal E^{aa}+\mathcal E^{ab}+\mathcal E^{bb}$，$M=M^a[h_b]+M^b[h_a]$（自分自身の場による項は 0）と分けると，$m_a^2m_b^2$ に比例するのは

$$
L\big|_{G^3m_a^2m_b^2}=V_4(h_a,h_a,h_b,h_b)-\frac1{64\pi G}\Big[2(\mathcal E^{aa},\mathcal E^{bb})+(\mathcal E^{ab},\mathcal E^{ab})+64\pi G\,(\mathcal E^{ab},M^a+M^b)+2(32\pi G)^2(M^a,M^b)\Big] \tag{12.2}
$$

である（$\frac16J_3h_1^3$ は $m_a^3m_b$ にしか効かない．$(M^a,M^a)$ は尺度のない積分）．運動量空間ではどの項も §10 の $K$ になる：$(\mathcal E^{ab},\mathcal E^{ab})$ が 5 本の線をもつ本来の 2 ループ，$(\mathcal E^{aa},\mathcal E^{bb})$ と $V_4$ は $a_5=0$（1 ループの積），$(\mathcal E^{ab},M)$ と $(M^a,M^b)$ は外側の線が 1 本または 2 本欠けた形．

**4 点頂点**．(8.3) の 2 次までを $\mathcal L$ に入れる．$C_{\alpha\beta\mu\nu}$ の 2 次の部分は $h_{\alpha\mu}h_{\beta\nu}+(hh)_{\alpha\mu}\eta_{\beta\nu}+\eta_{\alpha\mu}(hh)_{\beta\nu}-c_d[h_{\alpha\beta}h_{\mu\nu}+(hh)_{\alpha\beta}\eta_{\mu\nu}+\eta_{\alpha\beta}(hh)_{\mu\nu}]$（$(hh)_{\alpha\beta}=h_{\alpha\gamma}h^\gamma{}_\beta$），1 次の部分は §8.3．まとめて

$$
\begin{aligned}
\mathcal L_4=\ &-\tfrac12h_{\alpha\mu}h_{\beta\nu}\partial_\rho h^{\alpha\beta}\partial^\rho h^{\mu\nu}-(hh)_{\alpha\mu}\partial_\rho h^{\alpha\beta}\partial^\rho h^\mu{}_\beta+\tfrac{c_d}2\big(h_{\alpha\beta}\partial_\rho h^{\alpha\beta}\big)\big(h_{\mu\nu}\partial^\rho h^{\mu\nu}\big)+c_d(hh)_{\alpha\beta}\partial_\rho h^{\alpha\beta}\partial^\rho h\\
&+h^{\rho\sigma}h_{\alpha\mu}\partial_\rho h^{\alpha\beta}\partial_\sigma h^\mu{}_\beta-c_dh^{\rho\sigma}h_{\alpha\beta}\partial_\rho h^{\alpha\beta}\partial_\sigma h+(hh)_{\alpha\beta}\big(\partial_\mu h^{\alpha\nu}\partial_\nu h^{\beta\mu}-\partial_\mu h^{\alpha\mu}\partial_\nu h^{\beta\nu}\big).
\end{aligned}\tag{12.3}
$$

**源のテンソルの取り出し**．$\mathcal E^{ab}_{\kappa\lambda}$ は，3 点頂点の 3 本目に任意のテンソル $E^{\kappa\lambda}=E_1^\kappa E_2^\lambda$ を入れた $6\mathcal L_3(h_a,h_b,E)$（6 通りの並べ方の和）を $E_1,E_2$ の双線形式として読むことで得る．$E$ に付く微分は部分積分で他の 2 本に移す．$M^P_{\kappa\lambda}$ は §11 の $L_P^{(2)}$ の双線形式 $\mathcal B_P$（$L_P^{(2)}[h]=\mathcal B_P(h,h)$）から $M^P(E)=2\mathcal B_P(h,E)$．

### 12.2 静的な項（2PN の次数）

実装：[`feyn2.py`](pn3_scripts/feyn2.py)，[`feyn_g3.py`](pn3_scripts/feyn_g3.py)．$G^3m_a^2m_b^2/r^3$ の係数（$d\to3$）：

| 項 | 値 |
|---|---|
| $-\frac1{64\pi G}(\mathcal E^{ab},\mathcal E^{ab})$ | $10$ |
| $-\frac1{64\pi G}\,2(\mathcal E^{aa},\mathcal E^{bb})$ | $0$ |
| $V_4$ | $0$ |
| $-(\mathcal E^{ab},M^b)$，$-(\mathcal E^{ab},M^a)$ | $-10$，$-10$ |
| $-32\pi G\cdot2(M^a,M^b)$ | $13$ |
| 合計 | $3$ |

[`fokker_2pn.md`](fokker_2pn.md) の 2PN ラグランジアンで両粒子を静止させた値は $G^3\big[\frac{m_a^3m_b}{2r^3}+\frac{3m_a^2m_b^2}{r^3}+\frac{m_am_b^3}{2r^3}\big]$ で，$m_a^2m_b^2$ の係数は同じ 3 である．（2 つのラグランジアンは全微分だけ違いうるが，全微分は静止配置で 0 なので，静的な係数は一致しなければならない．なお文献の 2PN ラグランジアンの $\frac{19}4$ は，加速度の 2 次の項を除く書き換えをした後の値で，この比較の対象ではない．）

**手計算との照合**．静的な場合，§9.4 の $\mathcal E$ に粒子位置の接触項 $C:=h\Delta h$ を残すと $\mathcal E_{00}=\frac12A+C$，$\mathcal E_{ij}=-\frac14A_{ij}+\frac12\delta_{ij}(A+C)$（$A_{ij}=\partial_ih\partial_jh$，$A=A_{kk}$）．${\rm tr}\,\mathcal E=\frac34A+\frac12C$，${\rm TR}_{00}=\frac78A+\frac54C$，${\rm TR}_{ij}=-\frac14A_{ij}+\frac18\delta_{ij}A+\frac14\delta_{ij}C$ から

$$
\mathcal E:\Delta^{-1}{\rm TR}\,\mathcal E=\tfrac1{16}A_{ij}\Delta^{-1}A_{ij}+\tfrac{15}{32}A\Delta^{-1}A+\tfrac{15}8A\Delta^{-1}C+\tfrac{13}8C\Delta^{-1}C .
$$

$(ab)(ab)$ の部分：$\frac1{16}\cdot256\,[2\mathcal J(ab|ab)+2\mathcal J(ab|ba)]=-192\pi$，$\frac{15}{32}\cdot32^2\mathcal J_{\rm tr}=-960\pi$（$\mathcal J_{\rm tr}=\int\partial_ir_a^{-1}\partial_ir_b^{-1}\Delta^{-1}[\partial_jr_a^{-1}\partial_jr_b^{-1}]=-2\pi/r^3$，§10 の方法で計算），$\frac{15}8\cdot2048\pi=3840\pi$（$\Delta^{-1}C^{ab}=\frac{16G^2m_am_b}r(\frac1{r_a}+\frac1{r_b})$，$\int\partial r_a^{-1}\!\cdot\!\partial r_b^{-1}/r_b=2\pi/r^2$），$\frac{13}8\cdot(-2048\pi)=-3328\pi$．和は $-640\pi$ で，$-\frac1{64\pi}(-640\pi)=10$．同様に $M^b_{00}=\frac54\mu\delta_b$，$M^b_{ij}=\frac14\mu\delta_{ij}\delta_b$（$\mu=Gm_am_b/r$），${\rm TR}(M)_{00}=\mu$，${\rm TR}(M)_{ij}=\frac12\mu\delta_{ij}$ から $(M^a,M^b)=\frac{13}8\cdot(-\frac{\mu^2}{4\pi r})$，$-32\pi G\cdot2\cdot\frac12(\cdots)=13$．

（途中の誤り：$E_1,E_2$ の空間成分の内積の係数を $\eta_{\kappa\lambda}$ の係数と同一視していた．$\boldsymbol E_1\cdot\boldsymbol E_2=\eta(E_1,E_2)+E_1^0E_2^0$ なので時間成分を補う必要がある．$(M^a,M^b)$ の手計算 13 と合わないことから特定した．）

### 12.3 3PN の項（速度の 2 次，加速度の 1 次）

静的な項からの拡張は次の 4 点である．

**(a) 伝播関数**．$\Box^{-1}=(\Delta-c^{-2}\partial_t^2)^{-1}=\Delta^{-1}+c^{-2}\partial_t^2\Delta^{-2}+\mathcal O(c^{-4})$．$(X,Y)=\int X_{\kappa\lambda}\Box^{-1}{\rm TR}(Y)^{\kappa\lambda}$ の第 2 項は時間について部分積分して

$$
\int X\,\partial_t^2\Delta^{-2}\,{\rm TR}\,Y=-\int(\partial_tX)\,\Delta^{-2}\,{\rm TR}(\partial_tY)
$$

とする（作用は時間積分なので端の項は全微分）．運動量空間では中間の線の運動量を $l$ として $\Delta^{-1}\to-1/l^2$，$\Delta^{-2}\to1/l^4$ だから，被積分関数は

$$
(X,Y)\ \longrightarrow\ -\frac{X:{\rm TR}\,Y}{l^2}-\frac{(\partial_tX):{\rm TR}(\partial_tY)}{c^2\,l^4}. \tag{12.4}
$$

第 2 項はすでに $c^{-2}$ をもつので，$\partial_tX$，$\partial_tY$ は最低次（速度の 1 次）で足りる．

**(b) 源の時間微分**．場の源 $\mathcal E^{ab}$ は 2 本の線の積なので Leibniz 則で各線の時間微分に分ける（§11 の $D_t$）．質点の源は $M^P=C_P(t)\,h(\boldsymbol y_P(t),t)\,\delta(\boldsymbol x-\boldsymbol y_P(t))$ の形で，運動量表示ではデルタ関数が位相 $e^{-i\boldsymbol l\cdot\boldsymbol y_P(t)}$ をもつ 1 本の線として働く．したがって

$$
\partial_tM^P=C_P\,(\partial_th)\,\delta-i(\boldsymbol l\cdot\boldsymbol v_P)\,M^P+\dot C_P\,h\,\delta ,
$$

第 1 項は場の線の（位置を固定した）時間微分，第 2 項はデルタ関数の位相の微分である．第 3 項は $\dot C_P=\mathcal O(a_P/c^2)$ で，(12.4) の第 2 項の中では 3PN より高次になるので落とす．

**(c) 2 ループ積分で新しく現れる型**．3PN では分子に $\boldsymbol k\cdot\boldsymbol v$，$\boldsymbol q\cdot\boldsymbol v$ が 2 個まで付く．テンソル積分は $\delta^{ij}$ と $p^ip^j$ に分解し（階数 2 まで），スカラー積 $\boldsymbol k\cdot\boldsymbol p$ などを線の逆べきで書くと，§10 の $K(a_1,\dots,a_5)$ で指数が負（分子）のものになる．$a_5>0$ で $a_1,\dots,a_4$ がどれも 0 でないとき，三角則

$$
\begin{aligned}
(d-a_1-a_3-2a_5)K&=a_1\,\mathbf 1^+(\mathbf 5^--\mathbf 2^-)K+a_3\,\mathbf 3^+(\mathbf 5^--\mathbf 4^-)K\qquad(k\ \text{の輪}),\\
(d-a_2-a_4-2a_5)K&=a_2\,\mathbf 2^+(\mathbf 5^--\mathbf 1^-)K+a_4\,\mathbf 4^+(\mathbf 5^--\mathbf 3^-)K\qquad(q\ \text{の輪})
\end{aligned}
$$

のどちらを使うかで再帰が止まるかどうかが決まる．分子が線 1（$a_1<0$）にあるとき，$q$ の輪の規則は $\mathbf 1^-$ で $a_1$ をさらに下げるので止まらない．$k$ の輪の規則は $\mathbf 1^+$ で $a_1$ を 0 に近づけ，残りの項は $a_5$ か $a_4$ を 1 下げるので，$|a_1|+a_4+a_5$ が毎回 1 以上減り，$a_1=0$，$a_4=0$，$a_5=0$（いずれも $\Gamma$ 関数の積）で止まる．規則：

| 負の指数の位置 | 使う規則 |
|---|---|
| なし，$\{1\}$，$\{3\}$，$\{1,2\}$，$\{3,4\}$ | $k$ の輪 |
| $\{2\}$，$\{4\}$ | $q$ の輪 |
| $\{1,4\}$，$\{2,3\}$（対角） | 下の (12.5) |

（$\{1,3\}$，$\{2,4\}$ は一方の輪に線が 1 本しか残らず，尺度のない積分で 0．）対角の場合 $a_1=-n$，$a_4=-m$ はどちらの規則でも止まらないので，入れ子の 1 ループ積分として直接計算する．$((\boldsymbol q-\boldsymbol p)^2)^m=\sum_{i+j+s=m}\frac{m!}{i!j!s!}(q^2)^i(p^2)^j(-2\boldsymbol q\cdot\boldsymbol p)^s$ と展開し，$q$ 積分（線 2, 5，外線の運動量 $\boldsymbol k$）に§10 のテンソルの 1 ループ公式（係数 $G(\alpha,\beta;s,r)$）を使うと $(k^2)^{d/2-a_2+i-a_5+r}(p^2)^r(\boldsymbol k\cdot\boldsymbol p)^{s-2r}$ が出る（$\{[\delta]^r[k]^{s-2r}\}$ の項数は $s!/(2^rr!(s-2r)!)$）．$(\boldsymbol k\cdot\boldsymbol p)^M=2^{-M}(k^2+p^2-(\boldsymbol k-\boldsymbol p)^2)^M$ を展開して残りの $k$ 積分を行うと

$$
K(-n,a_2,a_3,-m,a_5)=\sum_{i+j+s=m}\frac{m!\,(-2)^s}{i!\,j!\,s!}\sum_{r=0}^{\lfloor s/2\rfloor}\frac{s!\;G(a_2-i,a_5;s,r)}{2^rr!(s-2r)!}\sum_{u+v+x=s-2r}\frac{(s-2r)!\,(-1)^x}{u!\,v!\,x!\,2^{s-2r}}\;G\big(a_2+a_5-i-r-u-n-\tfrac d2,\ a_3-x\big). \tag{12.5}
$$

これらの還元は，還元に使っていない 2 つの部分積分恒等式（$\partial_{\boldsymbol k}\cdot\boldsymbol k$ と $\partial_{\boldsymbol k}\cdot(\boldsymbol k-\boldsymbol p)$ から出るもの）

$$
\begin{aligned}
(d-2a_1-a_3-a_5)K&=a_3\,\mathbf 3^+(\mathbf 1^--p^2)K+a_5\,\mathbf 5^+(\mathbf 1^--\mathbf 2^-)K,\\
(d-a_1-2a_3-a_5)K&=a_1\,\mathbf 1^+(\mathbf 3^--p^2)K+a_5\,\mathbf 5^+(\mathbf 3^--\mathbf 4^-)K
\end{aligned}\tag{12.6}
$$

を，正負の指数の組 432 通り（計 864 本）で数値的に確かめてある（§15 の単体検査 G）．

（途中の誤り：はじめ「分子のある線を含まない輪の規則を使う」としていて，再帰が止まらなかった．上の停止性の議論のとおり，含む輪の規則でなければならない．）

**(d) 部分ごとの計算**．外部ベクトルを $(\boldsymbol v_a,\boldsymbol a_a)$，$(\boldsymbol v_b,\boldsymbol a_b)$，$(\boldsymbol v_a,\boldsymbol v_b)$ だけ残した 3 通りに分けて計算する（残さないベクトルは最初から 0 と置く）．3PN の項は速度の 2 次か加速度の 1 次なので，この 3 通りで全部の項が尽くされ，しかも $v_a^2$ の項と $v_b^2$ の項は 2 通りずつに現れる．この重複を検査に使う．各図は $d=3+j\delta$（$j=1,2,3$，$\delta=10^{-30}$）で数値評価し，$x_j=P_2/(j\delta)^2+P_1/(j\delta)+F$ を解いて極 $P_2,P_1$ と有限部分 $F$ を分ける．

**結果**．6 種類の図はどれも個別に有限であった（$|P_2|<10^{-86}$，$|P_1|<10^{-56}$）．合計は，$\boldsymbol v_{ab}=\boldsymbol v_a-\boldsymbol v_b$，$\boldsymbol a_{ab}=\boldsymbol a_a-\boldsymbol a_b$，$\boldsymbol n=(\boldsymbol y_a-\boldsymbol y_b)/r$ として

$$
\boxed{\;L\big|_{G^3m_a^2m_b^2c^{-6}}=\frac1{r^3}\Big[A\,v_{ab}^2+B\,(\boldsymbol n\cdot\boldsymbol v_{ab})^2-\tfrac32\,\boldsymbol v_a\cdot\boldsymbol v_b-\tfrac92(\boldsymbol n\cdot\boldsymbol v_a)(\boldsymbol n\cdot\boldsymbol v_b)\Big]+\frac C{r^2}\,\boldsymbol n\cdot\boldsymbol a_{ab}\;}\tag{12.7}
$$

$$
A=\frac{197}{18}+\frac{189\pi^2}{32},\qquad B=-\frac{221}6-\frac{567\pi^2}{32},\qquad C=\frac{47}2+\frac{337\pi^2}{64}.
$$

係数は数値（約 28 桁）で得られ，$p+q\pi^2$（$p,q$ 有理数）の形は整数関係の探索（PSLQ）で同定した．これは表示のためで，計算に使う値は数値のままでよい．

**$\pi^2$ の部分**．$\frac{d}{dt}\frac{\boldsymbol n\cdot\boldsymbol v_{ab}}{r^2}=\frac{v_{ab}^2-3(\boldsymbol n\cdot\boldsymbol v_{ab})^2}{r^3}+\frac{\boldsymbol n\cdot\boldsymbol a_{ab}}{r^2}$ だから，(12.7) の $\pi^2$ に比例する部分は

$$
\frac{189\pi^2}{32}\,\frac{d}{dt}\frac{\boldsymbol n\cdot\boldsymbol v_{ab}}{r^2}+\Big(\frac{337}{64}-\frac{189}{32}\Big)\pi^2\,\frac{\boldsymbol n\cdot\boldsymbol a_{ab}}{r^2}
=\text{（全微分）}-\frac{41\pi^2}{64}\,\frac{\boldsymbol n\cdot\boldsymbol a_{ab}}{r^2}
$$

である．$41\pi^2/64$ は 3PN の 2 体の運動方程式とエネルギーに現れる数（Living Review [1310.1528v6](https://arxiv.org/abs/1310.1528) 式 (339)，(340) の $G^3m_1^2m_2$，$G^3m_1m_2^2$ の項）と同じで，独立に再現された．有理数の部分を含む全体の照合は，$G^3$ の全部の部分を合わせた運動方程式で行う（§14）．

**検査**（[`g3_22.py`](pn3_scripts/g3_22.py)．1 つでも不合格なら結果を採用しない）：

| 検査 | 結果 |
|---|---|
| 極の相殺（3 つの部分，$c^{0}$ と $c^{-2}$ の次数） | 極の係数 $<10^{-56}$ |
| 有限部分が実数 | 虚部 $<10^{-20}$ |
| 静的な項が $3/r^3$（3 つの部分それぞれ） | 一致 |
| $v_a^2$ の項が $(\boldsymbol v_a,\boldsymbol a_a)$ と $(\boldsymbol v_a,\boldsymbol v_b)$ の部分で一致，$v_b^2$ も同様 | 一致（相対 $10^{-24}$ 以内） |
| $a\leftrightarrow b$ の入れ替え対称性（$\boldsymbol n\to-\boldsymbol n$） | 一致 |
| Lorentz 不変性（§13）：$\{3/r^3,\ (12.7)\}$ | $6\times10^{-13}$（Galilei 部分だけでは 45） |

(12.7) のうち $-\frac32\boldsymbol v_a\cdot\boldsymbol v_b-\frac92(\boldsymbol n\cdot\boldsymbol v_a)(\boldsymbol n\cdot\boldsymbol v_b)$ は Galilei 不変でない部分で，Lorentz 不変性が静的な項 $3/r^3$ から決める．$A,B,C$ は Galilei 不変な構造の係数で，Lorentz 不変性では検査されない（全微分の自由度を除いて 2 個の独立な数）．これらを直接検査するのは §14 の運動方程式での照合である．

## 13. Lorentz 不変性による検査

調和ゲージの条件も次元正則化も Lorentz 共変なので，Fokker 作用は Lorentz 変換で不変である．無限小のブースト（速度 $\boldsymbol w$）$\boldsymbol x'=\boldsymbol x-\boldsymbol wt$，$t'=t-\boldsymbol w\cdot\boldsymbol x/c^2$ で，世界線 $\boldsymbol y_a(t)$ は $\boldsymbol y'_a(t')=\boldsymbol y_a(t)-\boldsymbol wt$，$t=t'+\boldsymbol w\cdot\boldsymbol y_a/c^2$ に移るから，同じ時刻で比べた変分は

$$
\delta\boldsymbol y_a=-\boldsymbol wt+\frac{(\boldsymbol w\cdot\boldsymbol y_a)\,\boldsymbol v_a}{c^2}\qquad(\boldsymbol w\ \text{の 1 次で厳密}) \tag{13.1}
$$

である．第 1 項（Galilei 変換，$\delta_{\rm Gal}$：$\boldsymbol v_a\to\boldsymbol v_a-\boldsymbol w$）は PN 次数を変えず，第 2 項（$\delta_1$）は 1 つ上げる．$G$ と質量のべきを固定した部分 $L=\sum_nc^{-2n}L_{2n}$ ごとに，作用の不変性は

$$
\delta_{\rm Gal}L_{2n}+\delta_1L_{2n-2}=\frac{dF_{2n}}{dt} \tag{13.2}
$$

を要求する（$\delta_1$ は高階微分にも $\delta\boldsymbol y_a^{(k)}=\frac{d^k}{dt^k}[(\boldsymbol w\cdot\boldsymbol y_a)\boldsymbol v_a]$ として作用する）．左辺が全微分であることは，その一般化された Euler–Lagrange 式 $\sum_k(-\frac d{dt})^k\partial/\partial\boldsymbol y_a^{(k)}$ が任意の世界線で 0 になることと同値なので，乱数のジェットで数値的に確かめる（[`boost_check.py`](pn3_scripts/boost_check.py)，自動微分）．運動方程式を使わない検査なので，各部分を単独で試せる．

| 部分 | $\max|{\rm EL}(\delta L)|$ | Galilei 部分だけの大きさ |
|---|---|---|
| $G^1$，$c^{0},c^{-2},c^{-4}$ | $\le2.7\times10^{-15}$ | $1.3$，$7.4$ |
| $G^2m_a^2m_b$（有限部分と対数），2PN，3PN | $4.4\times10^{-14}$，$4.3\times10^{-13}$ | $2.6$，$9.8$ |
| $G^3m_a^3m_b$（有限部分と対数），3PN；極の部分 | $2.2\times10^{-12}$；不変 | $7.5$ |
| $G^3m_a^2m_b^2$，3PN | $6.3\times10^{-13}$ | $45$ |

検査できるのは (13.2) で下の次数と結びつく部分だけである．各次数の Galilei 不変な項（$\boldsymbol v_{ab}$，加速度だけで書ける項）は $\delta_{\rm Gal}$ で消えるので，この検査では見えない．たとえば (9.7) の $(347/36)(\boldsymbol n\cdot\boldsymbol a_a)/r^2$ と (12.7) の $A,B,C$ がそうである．

## 14. $G^3$ の全体の照合：Living Review の運動方程式

$G^3$ の 3 つの部分（$m_a^3m_b$：(9.6)，(9.7)；$m_a^2m_b^2$：$3/r^3$ と (12.7)；$m_am_b^3$：入れ替え）を合わせ，2 体の運動方程式（[1310.1528v6](https://arxiv.org/abs/1310.1528) 式 (339)）と照合する．§8.11 と同じく，既知の解を Euler–Lagrange 式に代入して $G$ と $x=1/c^2$ の次数ごとに 0 になることを見る．

**$G^3$ の係数**．一般化された Euler–Lagrange 式を $E=E_0+GE_1+G^2E_2+G^3E_3$（$E_k$ は $G^k$ の部分のラグランジアンのもの），解の加速度を $\boldsymbol a=G\boldsymbol a_1+G^2\boldsymbol a_2+G^3\boldsymbol a_3$ とする．解に沿うジェット（$\boldsymbol y,\boldsymbol v$ と高階の時間微分）を $J(G)=J_0+GW_1+G^2W_2+\cdots$，$J_0=(\boldsymbol y,\boldsymbol v,0,0,\dots)$ と書く．自由粒子の部分は $E_0=-M(\boldsymbol v)\,\boldsymbol a$（$M=\partial^2L_0/\partial\boldsymbol v\partial\boldsymbol v$）で加速度について厳密に 1 次だから，$E(J(G))=0$ の $G^3$ の係数は

$$
R:=E_3(J_0)+dE_2(J_0)[W_1]+dE_1(J_0)[W_2]+\tfrac12d^2E_1(J_0)[W_1,W_1]-M\boldsymbol a_3=0 \tag{14.1}
$$

である（$dE[W]$ は $J$ についての方向微分）．$W_1,W_2$ は運動方程式 $\ddot{\boldsymbol y}=G\boldsymbol a_1+G^2\boldsymbol a_2$ の解を $\boldsymbol y=\boldsymbol y_0+\boldsymbol v_0t+G\boldsymbol y_1(t)+G^2\boldsymbol y_2(t)$ と展開して

$$
\ddot{\boldsymbol y}_1=\boldsymbol a_1(\boldsymbol y_0+\boldsymbol v_0t,\boldsymbol v_0),\qquad
\ddot{\boldsymbol y}_2=\boldsymbol a_2(\boldsymbol y_0+\boldsymbol v_0t,\boldsymbol v_0)+\frac{\partial\boldsymbol a_1}{\partial\boldsymbol y}\boldsymbol y_1+\frac{\partial\boldsymbol a_1}{\partial\boldsymbol v}\dot{\boldsymbol y}_1 \tag{14.2}
$$

の右辺の $t=0$ での時間微分で与えられる（$W_k$ の第 $j$ 行が $\boldsymbol y_k^{(j)}(0)$）．時間微分は Taylor mode の自動微分で取る（入れ子の微分は階数について指数的に重いが，Taylor mode は線形）．(14.1) の各項はさらに $x$ の多項式で，$x^N$ の係数ごとに 0 でなければならない．$\boldsymbol a_k$ の $G^kx^n$ の係数は，式 (339) の 1 つの書き写し（`sims/two_body/lrr339.py`）を $G=1,2,3,4$ で評価して多項式の係数を解いて取り出す（書き写しを増やさない）．

**次元正則化とずらし**．極をもつ部分は $L={\rm FINITE}+{\rm POLE}\,[\frac1\varepsilon-n\ln\tilde r]$（$\tilde r=r\bar q^{1/2}/\ell_0$，$n$ は $G$ のべき）の形である．式 (339) は世界線をずらした変数で書かれている：$\boldsymbol y^{\rm dr}_a=\boldsymbol y_a+\boldsymbol\xi_a$，

$$
\boldsymbol\xi_a=\frac{G^2m_a^2}{c^6}\,\kappa_a\,\boldsymbol a_a,\qquad\kappa_a=\frac{11}{3\varepsilon}+\beta_a .
$$

$\boldsymbol\xi$ の 1 次で $L[\boldsymbol y+\boldsymbol\xi]=L+\sum_a\boldsymbol\xi_a\cdot E_a^{\rm N}$，$E_a^{\rm N}=-m_a\boldsymbol a_a-Gm_am_b\frac{\boldsymbol n}{r^2}[1+\varepsilon(c_0-\ln\tilde r)]$（$d$ 次元の Newton の力．$c_0$ はポテンシャルの規格化で決まる定数）だから，ずらしは

$$
-\kappa_aG^2m_a^3a_a^2-\kappa_aG^3m_a^3m_b\frac{\boldsymbol n\cdot\boldsymbol a_a}{r^2}\big[1+\varepsilon(c_0-\ln\tilde r)\big]
$$

を加える．$G^1$ の解の加速度も $d$ 次元では $\boldsymbol a^{\rm N}[1+\varepsilon(c_0-\ln\tilde r)]$ で，この $\varepsilon$ の部分が $G^2$ の極の項に掛かって有限の寄与を生む．以上から，(14.1) は

- 極の部分：$R_{\rm pole}=E[L_3^{\rm pole}](J_0)+dE[L_2^{\rm pole}][W_1]$，$\ L_2^{\rm pole}=\sum m_a^2m_b\,{\rm POLE}^{(2)}-\frac{11}3\sum_am_a^3a_a^2$，$\ L_3^{\rm pole}=\sum m_a^3m_b\big({\rm POLE}^{(3)}-\frac{11}3\frac{\boldsymbol n\cdot\boldsymbol a_a}{r^2}\big)$，
- 有限部分：${\rm FINITE}-n\,{\rm POLE}\ln r$ による (14.1) の各項に，$+\frac{11}3E\big[\sum m_a^3m_b\frac{(\boldsymbol n\cdot\boldsymbol a_a)\ln r}{r^2}\big](J_0)$ と $dE[L_2^{\rm pole}][-\boldsymbol a^{\rm N}\ln r\ \text{のジェット}]$ を加えたものに，$\sum_a\beta_aR_a$ と $c_0$ に比例する項を足したもの．$R_a=E\big[-m_a^3m_b\frac{\boldsymbol n\cdot\boldsymbol a_a}{r^2}\big](J_0)+dE[-m_a^3a_a^2][W_1]$

に分かれる（$\ell_0/\bar q^{1/2}=1$ の単位）．

**$c_0$ に比例する項**．力の因子から $-\frac{11}3c_0\,E\big[\sum m_a^3m_b\frac{\boldsymbol n\cdot\boldsymbol a_a}{r^2}\big](J_0)$，解のジェットから $c_0\,dE[L_2^{\rm pole}][W_1]$ が出る．後者は極の相殺 $R_{\rm pole}=0$ により $-c_0E[L_3^{\rm pole}](J_0)$ に等しいから，合計は

$$
-c_0\,E\Big[\sum m_a^3m_b\,{\rm POLE}^{(3)}\Big](J_0)=-\tfrac{11}3c_0\sum_aR_a
$$

である（右の等号は数値で確認．${\rm POLE}^{(3)}$ が全微分を除いて $\frac{11}3\frac{\boldsymbol n\cdot\boldsymbol a_a}{r^2}$ であることと，$m_a^3a_a^2$ の $\boldsymbol a_a\to\boldsymbol a_a+G\boldsymbol a^{\rm N}_a$ での 1 次の変化が $-2Gm_a^3m_b\frac{\boldsymbol n\cdot\boldsymbol a_a}{r^2}$ であることによる）．したがって定数は $B_a=\beta_a-\frac{11}3c_0$ の組合せで入る．

$c_0$ は自前の計算で決まる．§16 の計算系が出す $d$ 次元の Newton の項は $\frac{2(d-2)}{d-1}\tilde k\,Gm_am_b\,r^{2-d}$ で（$d=3+10^{-6}$ で 60 桁一致），力はその勾配だから $F^{\rm N}[1+\varepsilon(\frac32-\ln\tilde r)]$，すなわち $c_0=\frac32$ である．残る未知数は $\beta_1,\beta_2$ だけで，これは式 (339) のゲージ定数 $r'_1,r'_2$ に対応する．$\beta_a$ を最小二乗で決め，残りの成分が 0 になることを見る．

**結果**（[`eom_check.py 3`](pn3_scripts/eom_check.py)．質量 $1.3,0.7$，乱数の $\boldsymbol y,\boldsymbol v$，$r'=1$；(14.1) は 6 成分）：

| | 残差 | 大きさの目安（$M\boldsymbol a_3$） |
|---|---|---|
| $G^3c^0$，$G^3c^{-2}$（$\boldsymbol a_3=0$：下の次数どうしの整合） | $0$（$10^{-15}$ 以下） | — |
| $G^3c^{-4}$（2PN） | $5.5\times10^{-14}$ | $10$ |
| $G^3c^{-6}$（3PN），$\beta_a$ を決めたあと | $2.0\times10^{-14}$ | $3.9$ |
| 同，ずらしを入れる前 | $1.3$ | |
| 極の部分 $R_{\rm pole}$ | $3.0\times10^{-15}$ | $0.73$ |

別の配置（質量 $0.4,2.3$，別の乱数の点，$r'=0.6$）でも同様に合格した（保管庫の `check_eom_G3_*`）．決まった定数は $r'=1$ で $\beta_1=\beta_2=-0.778571428571$，$r'=0.6$ で $2.967483145707$，$2.967483145712$ で，どちらも

$$
\beta_a=\frac{11}3\Big[-2\ln\frac{r'_a\bar q^{1/2}}{\ell_0}-\frac{327}{1540}\Big],\qquad\text{すなわち}\quad
\boldsymbol\xi_a=\frac{11}3\frac{G^2m_a^2}{c^6}\Big[\frac1\varepsilon-2\ln\frac{r'_a\bar q^{1/2}}{\ell_0}-\frac{327}{1540}\Big]\boldsymbol a_a \tag{14.3}
$$

と 11 桁以上一致する．2 つの粒子で同じ値になること，$r'$ への依存が $-\frac{22}3\ln r'$ であることは，$\beta_a$ を 2 個の独立な未知数として決めた結果として出ている．(14.3) は Blanchet–Damour–Esposito-Farèse（[gr-qc/0311052](https://arxiv.org/abs/gr-qc/0311052)）のずらしとして記憶している式と同じ形である（原論文はこの環境で確認できていない）．

（途中の誤り：以前の版では $c_0$ に比例する項のうち $c_0\,dE[\sum m_a^2m_b{\rm POLE}^{(2)}][W_1]$ を「double zero なので 0」として落とし，$B_a=\beta_a+\frac{11}3c_0$ としていた．実際は 0 でなく符号が変わる．定数は当てはめに吸収されるので照合の合否には影響しなかったが，$\frac32$ の符号が文献の形と合わない原因だった．§17 で応答の項を機械的に生成するようにして見つかった．）

これで $G^3$ の 3PN までの部分は，係数 1 つ 1 つ（(9.7) の $347/36$，(12.7) の $A,B,C$，対数の係数，$G^2$ の極の部分，$G^1$ の部分の 2 次の応答を含む）が文献の運動方程式と照合された．

## 15. 検査の仕組み

計算の誤りを後から探すのではなく，誤った結果が通らない構造にする．現在あるのは次の 2 層である．

**単体検査**（[`verify_units.py`](pn3_scripts/verify_units.py)）．各部品を，その部品とコードを共有しない総当たりの計算と突き合わせる．

| | 対象 | 照合の相手 |
|---|---|---|
| A | 3 点・4 点頂点の添字表示 (8.8)，(12.3) | 厳密な作用密度（$(\eta+h)^{-1}$ を数値で作る）の $h\to\lambda h$ の展開係数．$\lambda$ 平面の円周上の Cauchy 積分で取り出す．時空 4 次元と 6 次元 |
| B | 縮約ルーチン `F3`，`cubic`，`quartic`，源の取り出し `source` | 乱数のテンソルと運動量による numpy の直接縮約 |
| C | 源どうしの縮約 $X:{\rm TR}\,Y$ | numpy |
| D | 線の時間微分，PN の重みの勘定 | $\gamma U^\mu U^\nu e^{-i\boldsymbol k\cdot\boldsymbol y(t)}$ の記号微分；$\boldsymbol v\to\lambda\boldsymbol v$，$\boldsymbol a\to\lambda^2\boldsymbol a$ の斉次性 |
| E | テンソル 1 ループ公式の組合せ因子 | 添字の置換の総当たり |
| F | 位置空間への Fourier 変換 | 直接の微分 |
| G | 2 ループの還元 | 2 つの三角則の一致，対称性，還元に使っていない恒等式 (12.6) の 864 本 |
| H | 2 ループ積分ルーチン `loop2` | 1 ループ積分の積に分かれる場合の独立な計算 |

**受入検査**．結果を組み立てるスクリプト（`g3_22.py` など）の中に，物理的な不変性（極の相殺，実数性，既知の静的な値，部分どうしの重複，入れ替え対称性，Lorentz 不変性）を検査として組み込み，全部通ったときだけ結果を保存する．

**この仕組みが見つけた誤り**（3PN の $m_a^2m_b^2$ の計算中）：

1. 2 ループの還元で三角則の選び方が誤っていて再帰が止まらなかった（§12.3 (c)）．
2. `loop2` で，外部ベクトルの因子（$\boldsymbol p\cdot\boldsymbol v_a$，$v_a^2$ など）が数値係数の側に混ざり，数でない係数がそのまま保存されていた（3PN で初めて現れる項）．構造の側へ移し，「係数は数である」ことを 2 か所で assert する．
3. 「有限部分は有理数」という検査は，許容誤差の範囲で必ず有理数近似が存在するので何も検査していなかった（実際の係数は $\pi^2$ を含む）．分母の上限を付けて意味のある検査にし，有理数でない係数は実数のまま持つ．
4. 検査の側の誤り 3 件（多項式の当てはめの打ち切り誤差，$\Gamma(\delta)^2$ の定数項，試験用の被積分関数の指数）．

3 と 4 は「検査そのものが正しく働いているか」を誰も検査していなかったことを示す．下の「検査の検出力」はこれを機械的に測る仕組みである．

**検査の検出力**（[`detect.py`](pn3_scripts/detect.py)）．どの検査も $L$ について線形な汎関数である．そこで，結果をずらして検査を再実行する代わりに，次のようにして「どの検査がどの誤りを検出できるか」を測る．$G$ のべき・質量・PN 次数を固定した部分について，次元と重みの合う回転不変な単項式（$\boldsymbol n,\boldsymbol v,\boldsymbol a,\dot{\boldsymbol a},\ddot{\boldsymbol a}$ の内積の積に $r$ のべきを掛けたもの）を全部並べて候補の空間とする．係数の誤りはこの空間の元 $\sum\theta_is_i$ である．各検査 $C$ について行列 $C(s_i)$ を乱数の点（点ごとに質量も変える）で評価すると，その核が「検査 $C$ に見えない誤り」である．全微分はどの検査にも見えないが無害で，任意のジェットでの Euler–Lagrange 写像の核として数えられるから，

$$
\text{検査 }C\text{ に見えない物理的な方向の数}={\rm rank}(\text{off-shell の Euler–Lagrange 写像})-{\rm rank}(C).
$$

検査の汎関数：Lorentz 不変性 $s\mapsto{\rm EL}(\delta_{\rm Gal}s)$（下の次数があるものは $s\mapsto{\rm EL}(\delta_1s)$ も）；試験粒子極限 $s\mapsto{\rm EL}_b(s)$（$m_a^nm_b$ の項だけ，$a$ は等速）；運動方程式 $s\mapsto{\rm EL}(s)(J_0)$ と，$G$ の次の次数での $s\mapsto d{\rm EL}(s)[W_1]$．

| 部分 | 独立な構造 | 全微分 | 物理的な方向 | Lorentz で未検出 | 試験粒子で未検出 | 運動方程式で未検出 | 全部で未検出 | 運動方程式なしで未検出 |
|---|---|---|---|---|---|---|---|---|
| $G^2m_a^2m_b$，1PN | 1 | 0 | 1 | 0 | 0 | 0 | 0 | 0 |
| $G^2m_a^2m_b$，2PN | 8 | 2 | 6 | 0 | 1 | 0 | 0 | 0 |
| $G^3m_a^3m_b$，2PN | 1 | 0 | 1 | 0 | 0 | 0 | 0 | 0 |
| $G^3m_a^2m_b^2$，2PN | 1 | 0 | 1 | 0 | — | 0 | 0 | 0 |
| $G^3m_a^3m_b$，3PN | 8 | 2 | 6 | 3 | 1 | 0 | 0 | 1 |
| $G^3m_a^2m_b^2$，3PN | 5 | 1 | 4 | 2 | — | 0 | 0 | 2 |
| $G^2m_a^2m_b$，3PN | 56 | 20 | 36 | 13 | 14 | 3 | 2 | 7 |

読み取れること：

- $G^3$ の 3PN は，§14 の運動方程式の照合を加える前は $m_a^3m_b$ に 1 方向，$m_a^2m_b^2$ に 2 方向の未検出が残っていた（(9.7) の $\boldsymbol n\cdot\boldsymbol a_a$ の項と，(12.7) の Galilei 不変な係数）．これは以前は判断で述べていたことで，いまは計算で出る．照合を加えたあとは 0 である．
- $G^2$ の 3PN には全部の検査を合わせても 2 方向が残る．直接調べると（`detect.py transverse`），運動方程式の汎関数に見えない 3 方向は $\boldsymbol n$ に垂直な加速度の積 $a_{a\perp}^2$，$\boldsymbol a_{a\perp}\cdot\boldsymbol a_{b\perp}$，$a_{b\perp}^2$（$\boldsymbol a_\perp=\boldsymbol a-\boldsymbol n(\boldsymbol n\cdot\boldsymbol a)$）で，このうち $a_{b\perp}^2$ だけが試験粒子極限で見える．これらは Newton の解の上で 2 次で消える項（double zero）で，運動方程式には 4PN から効くので，3PN の運動方程式には影響しない．ラグランジアンそのものの係数としては，$G^2$ の部分を 2 つの独立な方法（§8 の 2 中心積分と §9 の 1 体の計量）で導いて任意のジェットで Euler–Lagrange 式を比べた照合（§9.6）だけが検査している．
- 検査の側の誤りもこの計算で見つかった：はじめ試験粒子極限の汎関数に質量を入れ替えた項（$m_b^nm_a$）が混ざっていて，見えないはずの方向を検出できると数えていた．

**方針**．結果の基準は「計算できること」（検査を通った評価器があること）で，初等関数で書けるかどうかは問わない．係数を有理数や $\pi^2$ の組合せに直すこと，回転不変な形に書き直すことは，ただで得られるときか検査として役に立つときだけ行う．初等関数にならない積分は，積分で定義された関数のまま誤差評価つきの数値評価器として持つ．

## 16. 自動生成の計算系（静的な部分，$G^4$ まで）

§11–§12 の計算系では，頂点の添字表示 (8.8)，(12.3)，部分ごとの図の一覧 (12.2)，各図の係数を手で書いていた．これらを式の定義から機械的に生成する計算系を作った（[`auto.py`](pn3_scripts/auto.py)）．手で与えるのは作用の定義と場の方程式だけである．現在は静的な部分（速度 0）に限る．

**係数の型**．式は $\mathbb Q$ 上の多項式環の元として持つ．生成元は，運動量どうしの内積，伝播関数 $1/(\sum k)^2$，$c_d$，$d$，$\pi$ で，計算の始めに全部宣言する．宣言していない記号は係数に入れない（§15 の誤り 2 が型として起こらない）．

**任意の次数の頂点**．$\mathfrak g^{\mu\nu}=\eta^{\mu\nu}+h^{\mu\nu}$ の逆を $N_{\mu\nu}=\sum_{k\ge0}(-1)^k(h\eta h\cdots h)_{\mu\nu}$（$h$ が $k$ 個の鎖）と書くと，ゲージ固定した作用密度は

$$
\mathcal L=-\tfrac12\big(N_{\alpha\mu}N_{\beta\nu}-c_dN_{\alpha\beta}N_{\mu\nu}\big)\mathfrak g^{\rho\sigma}\partial_\rho h^{\alpha\beta}\partial_\sigma h^{\mu\nu}+N_{\alpha\beta}\big(\partial_\mu h^{\alpha\nu}\partial_\nu h^{\beta\mu}-\partial_\mu h^{\alpha\mu}\partial_\nu h^{\beta\nu}\big) \tag{16.1}
$$

である．微分の付く 2 つの場を行列 $B,C$，微分のベクトルを $D_B,D_C$ と書くと，添字の縮約はすべて行列の鎖になる：

$$
N_{\alpha\mu}N_{\beta\nu}B^{\alpha\beta}C^{\mu\nu}={\rm tr}(BNCN),\quad N_{\alpha\beta}N_{\mu\nu}B^{\alpha\beta}C^{\mu\nu}={\rm tr}(NB)\,{\rm tr}(NC),\quad
N_{\alpha\beta}\partial_\mu B^{\alpha\nu}\partial_\nu C^{\beta\mu}=D_B\!\cdot\!CNB\!\cdot\!D_C,\quad N_{\alpha\beta}\partial_\mu B^{\alpha\mu}\partial_\nu C^{\beta\nu}=D_B\!\cdot\!BNC\!\cdot\!D_C .
$$

$n$ 個の異なる場 $f_1,\dots,f_n$ についての多重線形な係数（$\mathcal L(\sum\epsilon_if_i)$ の $\epsilon_1\cdots\epsilon_n$ の係数）は，$B,C$ に入る場の順序対，残りの場の $N$ の 2 つの鎖と $\mathfrak g^{\rho\sigma}$ の $h$（高々 1 個）への振り分け，鎖の中の順序，のすべてについての和である．場のテンソルは外積 $c\,X^{(\mu}Y^{\nu)}$ の和と $\eta$ の倍数で持ち，必要な演算は「ベクトル・行列の鎖・ベクトル」と「行列の鎖のトレース」の 2 つだけである．(8.8)（$n=3$）と (12.3)（$n=4$）はこの一般式の特別な場合で，5 点頂点にも新しい手計算は要らない．

**質点の頂点**．$\sqrt{-g}=(-\det\mathfrak g^{\mu\nu})^{c_d}$ より $g_{\mu\nu}=\det(1+h\eta)^{c_d}N_{\mu\nu}$ だから，

$$
L_P=-m\sqrt{-g_{\mu\nu}U^\mu U^\nu}=-m\Big[\exp\!\big(c_d\,{\rm tr}\ln(1+h\eta)\big)\cdot\big(-N_{\mu\nu}U^\mu U^\nu\big)\Big]^{1/2},\qquad{\rm tr}\ln(1+h\eta)=\sum_{j\ge1}\frac{(-1)^{j+1}}j{\rm tr}\big((h\eta)^j\big). \tag{16.2}
$$

多重線形な係数は，$\epsilon_i^2=0$ とした級数（場の添字集合の部分集合ごとに係数を持ち，積は互いに素な部分集合についての畳み込み）で $\exp$ と平方根を展開して得る．$\exp$ は集合の分割についての和，$(1+X)^{1/2}$ は分割のブロック数 $j$ に係数 $\frac12(\frac12-1)\cdots(\frac12-j+1)$ を掛けた和になる．1 次は $-\frac m2(T_\kappa T_\lambda+c_d\eta_{\kappa\lambda})h^{\kappa\lambda}$（静止，$T=(1,\boldsymbol 0)$）．

**高次の場**．場の方程式 $\frac1{32\pi G}\delta\!\int\!\mathcal L/\delta h+\delta L_{\rm matter}/\delta h=0$ の 2 次の部分は $\delta\!\int\!\mathcal L_2/\delta h^{\kappa\lambda}=\Box(h_{\kappa\lambda}-c_d\eta_{\kappa\lambda}h)$ だから，残りを源 $\mathfrak S$ として

$$
h=-\Box^{-1}{\rm INV}(\mathfrak S),\qquad{\rm INV}(X)=X-\tfrac12\eta\,{\rm tr}X,\qquad\mathfrak S=\frac{\delta}{\delta h}\!\int(\mathcal L_3+\mathcal L_4+\cdots)+32\pi G\frac{\delta L_{\rm matter}}{\delta h}. \tag{16.3}
$$

（${\rm INV}$ は $Y=X-c_d\eta\,{\rm tr}X$ の逆：${\rm tr}Y=(1-c_d(d+1)){\rm tr}X=-\frac2{d-1}{\rm tr}X$ より $X=Y-\frac12\eta\,{\rm tr}Y$．）源は頂点に試験テンソル $E=E_1\otimes E_2$ を 1 本入れた多重線形形式として生成し，$E_1,E_2$ についての双線形式からテンソルを読む（§12.1）．静的な場合 $-\Delta^{-1}\to+1/l^2$．1 次の源 $32\pi G\cdot(-\frac m2)(TT+c_d\eta)\delta$ からは ${\rm INV}(TT+c_d\eta)=TT$ により $h_1=-4Gm\,u\,TT$ が再現される（単体検査 U3．この検査が (16.3) の符号を固定する）．

**図の和**．$G^n$ の部分は，切り詰めた場 $h_1+\cdots+h_{k}$ を作用に代入した値の $G^n$ の項である．作用は解のまわりで停留するので $k=\lceil n/2\rceil$ で足り，$k$ を大きくしても値は変わらない．これを機械的に行う：場の種類（$h_1^a,h_1^b,h_2^{aa},h_2^{ab},h_2^{bb}$）の多重集合で，次数の和と質量の内訳が合うものを全部並べ，$\mathcal L_m(h)=\frac1{m!}{\rm ML}_m(h,\dots,h)$ から同じ種類が $n_i$ 個あるごとに $1/n_i!$ を掛ける．組合せの規則はこれだけで，§12 の $-\frac1{64\pi G}\cdot2\cdot32\pi G\cdot(-64)$ のような係数は現れない．世界線上の $h_1$ の自己場（$\int d^dk/k^2$ が因子として分かれる）だけは 0 として最初から除く．

**運動量の割り当て**．各項の伝播関数の運動量（発生点の運動量の部分和）を，ループの運動量族 $\{k,q,k-p,q-p,k-q\}$（2 ループ），$\{k,k-p\}$（1 ループ）に当てはめる線形変換を総当たりで探す．当てはまらず，しかもあるループ運動量がどの伝播関数にも現れない場合は尺度のない積分として 0，それ以外は例外とする．

**単体検査**（[`verify_auto.py`](pn3_scripts/verify_auto.py)．`auto.py` とコードを共有しない）：

| | 対象 | 照合の相手 | 誤差 |
|---|---|---|---|
| U1 | $n=2,\dots,5$ 点の場の頂点 | 厳密な作用密度（$(\eta+h)^{-1}$ を数値で作る）の $\epsilon_1\cdots\epsilon_n$ の係数．$n$ 次元トーラス上の Cauchy 積分で取り出す | $4\times10^{-16}$ – $7\times10^{-8}$ |
| U2 | $n=1,\dots,4$ 次の質点の頂点 | $-\sqrt{-g_{00}}$，$g_{\mu\nu}=\det(1+h\eta)^{c_d}(\eta+h)^{-1}_{\mu\nu}$ の同じ係数 | $2\times10^{-16}$ – $3\times10^{-10}$ |
| U3 | 場の方程式 (16.3) | 1 次の場 $h_1=-4mu\,TT$ | 0 |

**受入検査**（[`auto_check.py`](pn3_scripts/auto_check.py)．比べる相手の値は保管庫から読む）：

| 部分 | 切り詰め | 自動生成の値 | 既存の結果 |
|---|---|---|---|
| $G\,m_am_b/r$ | $h_1$ | $1$（場の頂点 $-1$，世界線 $+1,+1$） | $1$ |
| $G^2m_a^2m_b/r^2$ | $h_1$ | $-\frac12$（$+2-\frac52$：§8.4 の手計算と同じ内訳） | $-\frac12$ |
| 同 | $h_1+h_2$ | $-\frac12$（追加の 4 項 $-1,+2,+1,-2$ の和が 0） | $-\frac12$ |
| $G^3m_a^3m_b/r^3$ | $h_1+h_2$ | $\frac12$ | $\frac12$（§9.7） |
| $G^3m_a^2m_b^2/r^3$ | $h_1+h_2$ | $3$ | $3$（§12.2） |

極はどれも $10^{-58}$ 以下．$G^2$ で切り詰めを変えても値が変わらないことは，場の方程式・伝播関数・源の規格化が互いに整合していることの検査になっている．

（途中の誤り：はじめ (16.3) の運動量表示で $-\Delta^{-1}\to-1/l^2$ としていて $h_2$ の符号が逆だった．$G^2$ では $h_2$ について 1 次の項が打ち消すので現れず，$G^3$ で $-\frac72$，$-9$ となって現れた．）

### 16.1 任意のループ数の積分：部分積分恒等式の線形消去

$G^4$ の静的な項は発生点が 5 個で 3 ループになる．図ごとに簡約の規則（三角則など）を選ぶ方式は §12.3 (c) のような誤りの元なので，ループ数にも図にもよらない方式にした（[`ibp.py`](pn3_scripts/ibp.py)）．グラフの情報も，図に固有の規則も使わない．

**族**．$L$ ループの項の伝播関数の運動量を $q_j=c_{j0}\,\boldsymbol p+\sum_{i=1}^Lc_{ji}\boldsymbol l_i$（$c$ は整数）と書く．内積 $\boldsymbol l_i\cdot\boldsymbol l_k$，$\boldsymbol l_i\cdot\boldsymbol p$ は $N=L(L+1)/2+L$ 個あるので，項に現れる伝播関数（3 ループで高々 7 本）に補助の形式を加えて $N$ 個の独立な $q_j^2$ にする．すると分子の内積はすべて $q_j^2$ と $p^2$ の 1 次式で，積分は指数の組 $a\in\mathbb Z^N$ で指定される：

$$
I(a)=\int\prod_{i=1}^L\frac{d^dl_i}{\pi^{d/2}}\ \prod_{j=1}^N\frac1{(q_j^2)^{a_j}},\qquad p^2=1 .
$$

（補助の形式の指数は 0 以下．）ループ運動量には発生点の運動量のうち $L$ 個をそのまま使うので，§16 の「運動量の割り当て」の総当たりも要らない．

**恒等式**．$i=1,\dots,L$ と $\boldsymbol v\in\{\boldsymbol l_1,\dots,\boldsymbol l_L,\boldsymbol p\}$ について，全微分の積分が 0 であること

$$
0=\int\prod\frac{d^dl}{\pi^{d/2}}\ \frac{\partial}{\partial l_i^\mu}\Big[v^\mu\prod_j(q_j^2)^{-a_j}\Big]
=d\,\delta_{\boldsymbol v,\boldsymbol l_i}\,I(a)-\sum_j2a_jc_{ji}\int\frac{q_j\cdot v}{q_j^2}\prod(\cdots)
$$

に，$q_j\cdot v=\sum_mw^{(j,v)}_m\,q_m^2+w^{(j,v)}_0$（族が完全なので必ずこう書ける）を代入すると

$$
d\,\delta_{\boldsymbol v,\boldsymbol l_i}\,I(a)-\sum_j2a_jc_{ji}\Big[w^{(j,v)}_0\,I(a+e_j)+\sum_mw^{(j,v)}_m\,I(a+e_j-e_m)\Big]=0 \tag{16.4}
$$

という $L(L+1)$ 本の関係が各 $a$（種）について得られる．係数 $w$ は族から機械的に計算する．

**線形消去**（Laporta の方法）．積分に「線の本数，正の指数の和，分子のべきの和」の順で複雑さの順序を付ける．必要な積分を含む範囲の種から (16.4) を全部生成し，簡単な種から順に，各関係式でいちばん複雑な積分を消去していく．最後に残る積分（基本積分）は分子をもたない．$d$ は有理数 $3+j\delta$ として与え，消去は有理数の厳密な演算で行う（係数に近似が入らない）．尺度のない部分（下の評価で 0 になる線の組）は最初に除く．

**基本積分の評価**．残った積分は，ループ運動量を 1 つずつ，ちょうど 2 本の伝播関数だけがそれに依存する順に積分できる形（直列・並列に分解できるグラフ）である．ループ運動量の格子 $\mathbb Z^L$ の原始ベクトル $\boldsymbol v$ で，2 本 $q_i,q_j$ 以外の伝播関数が依存しない方向を取り，$\boldsymbol v$ が座標軸になるように行列式 $\pm1$ の整数行列で座標を取り直す（Jacobian は 1）．その座標 $\boldsymbol t$ について $q_i=\boldsymbol A+\alpha\boldsymbol t$，$q_j=\boldsymbol B+\beta\boldsymbol t$ だから

$$
\int\frac{d^dt}{\pi^{d/2}}\frac1{((\boldsymbol A+\alpha\boldsymbol t)^2)^x((\boldsymbol B+\beta\boldsymbol t)^2)^y}
=|\alpha|^{-2x}|\beta|^{-2y}\,G(x,y)\,\Big[\frac{(\beta\boldsymbol A-\alpha\boldsymbol B)^2}{(\alpha\beta)^2}\Big]^{\frac d2-x-y},\qquad
G(x,y)=\frac{\Gamma(\frac d2-x)\Gamma(\frac d2-y)\Gamma(x+y-\frac d2)}{\Gamma(x)\Gamma(y)\Gamma(d-x-y)} \tag{16.5}
$$

で，新しい伝播関数 $\beta\boldsymbol A-\alpha\boldsymbol B$（指数 $x+y-\frac d2$，実数）に置き換わり，ループが 1 つ減る．同じ運動量（符号を除く）の伝播関数は指数を足す．あるループ方向に依存する伝播関数が 1 本以下なら尺度のない積分で 0．どの 2 本もこの条件を満たさなければ例外とする（今回の計算では起きなかった：本来の 3 ループ図は消去の段階で下の線の組に落ちる）．

**単体検査**（[`verify_ibp.py`](pn3_scripts/verify_ibp.py)）：

| | 内容 | 誤差 |
|---|---|---|
| I1 | 2 ループの還元（分子が任意の線にある 15 個の積分）を [`kite.py`](pn3_scripts/kite.py)（三角則による独立な実装）と比較 | $2\times10^{-105}$ |
| I2 | (16.5) の入れ子の評価が，ループ運動量の単模変換・$\boldsymbol p$ のずらし・伝播関数の並べ替えで不変 | $10^{-121}$ |
| I3 | 入れ子の評価を，2 ループで因子に分かれる・入れ子になる場合の `kite.py` と比較 | $10^{-105}$ |
| I4 | 本来の 3 ループ図（7 本の線）に分子（線の運動量どうしの内積，3 次まで）を付けた積分を，ループ運動量も補助の形式も異なる 2 つの族で計算して比較 | $9\times10^{-119}$ |

（途中の誤り：はじめ (16.5) の各段で座標を取り直さず，元の座標のまま次の方向を選んでいた．残りの変数の格子の原始ベクトルが元の格子の原始ベクトルとは限らないので，Jacobian に整数のべきのずれが入ることがある．$G^1$–$G^3$ と $G^4m_a^4m_b$ はたまたま影響を受けず，$G^4$ の $m_a^3m_b^2$ と $m_a^2m_b^3$ の値が入れ替え対称にならないこと（$-6$ と $\frac{99}8$）で見つかった．食い違いは 36 項のうち 1 つの配置に絞られ，同じグラフの 2 つの基本積分に違う値が出ていた．I2 がこれを固定する検査である．）

### 16.2 $G^4$ の静的な項

$S_4$ は $h_1+h_2$ を作用に代入した値の $G^4$ の項である（$h_3$ について 1 次の項は $h_2$ の方程式で消える）：5 点頂点，4 点頂点に $h_2$ を 1 本，3 点頂点に $h_2$ を 2 本，質点の 2–4 次の頂点．図の種類ごとの値（$G^4m_a^3m_b^2/r^4$ の係数．$d=3+\varepsilon$）：

| 種類（場の多重集合） | 有限部分 | $1/\varepsilon$ |
|---|---|---|
| 場の頂点 $h_1^a,h_2^{aa},h_2^{bb}$ | $-71.1430792825$ | $\frac{96}5$ |
| 場の頂点 $h_1^a,h_2^{ab},h_2^{ab}$（本来の 3 ループ図を含む） | $86.0241117087$ | $-\frac{64}3$ |
| 場の頂点 $h_1^b,h_2^{aa},h_2^{ab}$ | $25.6051280971$ | $-4$ |
| 場の頂点 $h_1^a,h_1^a,h_1^a,h_2^{bb}$ | $56.9438266542$ | $-\frac{76}5$ |
| 場の頂点 $h_1^a,h_1^a,h_1^b,h_2^{ab}$ | $-156.893664357$ | $\frac{112}3$ |
| 場の頂点 $h_1^a,h_1^b,h_1^b,h_2^{aa}$ | $57.4636771799$ | $-16$ |
| 5 点頂点 | $0$ | $0$ |
| 世界線 $a$：$h_2^{ab},h_2^{ab}$ | $\frac92$ | $0$ |
| 世界線 $b$：$h_2^{aa},h_2^{ab}$ | $4$ | $0$ |
| 世界線 $b$：$h_1^a,h_1^a,h_2^{ab}$ | $-\frac{25}2$ | $0$ |
| 合計 | $-6$ | $0$ |

（表に無い世界線の項は 0．）個々の種類は極と無理数の有限部分をもつが，和は極がなく有理数である（極の係数 $<10^{-57}$）．結果：

$$
\boxed{\;L\big|_{G^4,\ {\rm 静的}}=-\frac{G^4}{r^4}\Big[\tfrac38\big(m_a^4m_b+m_am_b^4\big)+6\big(m_a^3m_b^2+m_a^2m_b^3\big)\Big]\;}\tag{16.6}
$$

**検査**（[`auto_check.py`](pn3_scripts/auto_check.py)）：

| 検査 | 結果 |
|---|---|
| $G^1$–$G^3$ の静的な値（上の表）を，一般の還元（`ibp.py`）でも再現 | $1,\ -\frac12,\ \frac12,\ 3$ |
| $G^4m_a^4m_b$：1 体の計量の方法（§9.9）の値 | $-\frac38$ を再現（個々の種類の極 $\pm\frac8{15}$ は相殺） |
| $G^4m_a^3m_b^2$ と $G^4m_a^2m_b^3$ の入れ替え対称性 | 一致（$-6$） |
| 極 | なし |

$m_a^3m_b^2$ の値 $-6$ を直接検査する相手は入れ替え対称性だけで，これは図の向きを変えた同じ計算である．独立な照合は $G^4$ の運動方程式（式 (339) の $G^4$ の項）で行った（§17：自由な定数なしで一致）．これで 2 体の 3PN の Fokker ラグランジアンに必要な部分（$G^1$–$G^4$）はすべて得られた．

## 17. $G^4$ の照合と，任意の次数の照合器

§14 の照合を $G^4$ に進める．$G^3$ では解のジェット $W_1,W_2$ と応答の項 (14.1) を次数ごとに手で展開したが，$G^4$ では項の数が増え（$E_1$ の 3 次の応答，$E_2$ の 2 次の応答，$E_3$ の 1 次の応答），手で並べるのは §14 の「途中の誤り」のような間違いの元になる．そこで任意の次数 $G^Kx^N$ で使える照合器にした（[`eom_check.py`](pn3_scripts/eom_check.py)，[`onshell.py`](pn3_scripts/onshell.py)）．

**式 (339) の係数関数**．書き写し `sims/two_body/lrr339.py` を記号（位置・速度・質量・$G$・$x=1/c^2$）で評価し，$G^kx^n$ の係数 $\boldsymbol a_{kn}(\boldsymbol y,\boldsymbol v)$ を $\frac1{k!n!}\partial_G^k\partial_x^n|_{0}$ で取り出す．書き写しは 1 つのままである．

**解のジェット**．解を $\boldsymbol y(t)=\boldsymbol y_0+\boldsymbol v_0t+\sum_{k\ge1,m\ge0}G^kx^m\boldsymbol y_{km}(t)$ と書くと，

$$
\ddot{\boldsymbol y}_{KM}(t)=\big[s^Kx^M\big]\ \sum_{k,n}s^kx^n\,\boldsymbol a_{kn}\Big(\boldsymbol y_0+\boldsymbol v_0t+\sum s^jx^m\boldsymbol y_{jm}(t),\ \boldsymbol v_0+\sum s^jx^m\dot{\boldsymbol y}_{jm}(t)\Big) \tag{17.1}
$$

（$[s^Kx^M]$ は形式変数 $s,x$ のべきの係数．右辺には $k<K$ の $\boldsymbol y_{km}$ しか効かない）．係数は $s$ について $K$ 回，$x$ について $M$ 回の微分で取り，$t$ についての Taylor 係数（$W_{KM}$ の各行）は Taylor mode の自動微分で取る．(14.2) はこの式の $K=1,2$，$x$ についてまとめた場合である．

**残差**．$E_{k'n}$ を $G^{k'}x^n$ の部分のラグランジアンの一般化された Euler–Lagrange 式とすると，$G^Kx^N$ の係数は

$$
R_{KN}=-\sum_jM_j\boldsymbol a_{K,N-j}+\sum_{k',n}\ \sum_{\{(k_i,m_i)\}}\frac1{\prod({\rm 重複度})!}\ d^rE_{k'n}(J_0)\big[W_{k_1m_1},\dots,W_{k_rm_r}\big],\qquad\sum_ik_i=K-k',\ \sum_im_i=N-n \tag{17.2}
$$

で，和は $(k_i,m_i)$ の多重集合についてとる（$r=0$ は $E_{k'n}(J_0)$ そのもの）．(14.1) は $K=3$ の場合である．極の部分に掛かる $\varepsilon$ の 1 次の部分は，(17.2) の方向の 1 つをジェットの $\varepsilon$ 微分（Newton の加速度に $1+\varepsilon(c_0-\ln\tilde r)$ を掛けたときの変化）に置き換えた和である．

**定数**．$c_0=\frac32$（§14）．$\beta_a$ は $G^3$ で決まった値 (14.3) をそのまま使う．$G^4$ では自由な定数は無い．

**結果**（質量 $1.3,0.7$，$r'=1$；$G^2$，$G^3$ は以前の結果の再現）：

| | 残差 | 大きさの目安 | 自由な定数 |
|---|---|---|---|
| $G^2$：$c^{-2},c^{-4},c^{-6}$ | $8.9\times10^{-16}$，$1.0\times10^{-15}$，$5.0\times10^{-16}$ | $2.1$，$0.50$，$0.15$ | 0 |
| $G^3$：$c^{-4}$，$c^{-6}$ | $5.5\times10^{-14}$，$2.0\times10^{-14}$ | $10$，$3.9$ | 2（$\beta_1,\beta_2$） |
| $G^4$：$c^0,c^{-2},c^{-4}$（$\boldsymbol a_4=0$：下の次数どうしの整合） | $0$ | — | 0 |
| $G^4$：$c^{-6}$（3PN） | $5.9\times10^{-14}$ | $37$ | 0 |
| 同，ずらしを入れる前 | $7.3$ | | |
| $G^4$ の極の部分 | $1.5\times10^{-15}$ | $4.7$ | |

別の配置（質量 $0.4,2.3$，別の乱数の点，$r'=0.6$）でも，$G^3$：$4.4\times10^{-15}$（2PN），$9.3\times10^{-15}$（3PN，目安 $1.7$）；$G^4$ の 3PN：$2.0\times10^{-14}$（目安 $6.0$，自由な定数なし），極の部分 $9\times10^{-16}$ であった（保管庫の `check_eom_G3_*`，`check_eom_G4_*`）．

**定数の整合**．診断として $G^4$ で $\beta_1,\beta_2,c_0$ を 3 つとも自由にして当てはめると階数は 2 で，決まるのは

$$
c_0=1.5000000000,\qquad m_1^2\beta_1-m_2^2\beta_2=-0.9342857143
$$

である．前者は自前で導いた $\frac32$，後者は $G^3$ で決まった $\beta_a$ から計算した値 $-0.9342857143$ と一致する（別の配置でも $c_0=1.5000000000$，組合せは $-15.2231885375$ で両者一致）．$G^4$ で $\beta_1,\beta_2$ の 1 つの組合せしか決まらないのは次の理由による．ずらし $\boldsymbol\xi_a=\lambda_a\boldsymbol a_a^{\rm N}$（$\lambda_a=G^2m_a^2\beta_a$）が Newton の運動方程式に与える変化の静的な部分は，$\boldsymbol N=\boldsymbol n/r^2$ として，粒子 1 について

$$
-m_1\ddot{\boldsymbol\xi}_1+\frac{\partial\boldsymbol F_1}{\partial\boldsymbol d}(\boldsymbol\xi_1-\boldsymbol\xi_2)
=\big[-\lambda_1(m_1+m_2)+\lambda_1m_2+\lambda_2m_1\big]G^2m_1m_2\,(\partial\boldsymbol N\cdot\boldsymbol N)
=G^2m_1^2m_2(\lambda_2-\lambda_1)\,(\partial\boldsymbol N\cdot\boldsymbol N)
$$

（$\boldsymbol\xi_1=-\lambda_1Gm_2\boldsymbol N$，$\boldsymbol\xi_2=\lambda_2Gm_1\boldsymbol N$，$\ddot{\boldsymbol\xi}_1$ の静的な部分は $-\lambda_1Gm_2\,\partial\boldsymbol N\cdot(\boldsymbol a_1-\boldsymbol a_2)=\lambda_1G^2m_2(m_1+m_2)\partial\boldsymbol N\cdot\boldsymbol N$）で，$\lambda_1=\lambda_2$ のとき 0 になる．すなわち $m_1^2\beta_1=m_2^2\beta_2$ の方向は $G^4$ の静的な運動方程式を変えない．

**この照合が検査するもの**．(16.6) の $-\frac38$ と $-6$；$G^3$ の部分（(9.7)，(12.7)，極と対数）の 1 次の応答；$G^2$ の部分の 2 次の応答（$G^2$ の 3PN で加速度について 2 次の項はここで初めて効く）；$G^1$ の部分の 3 次の応答．これで 2 体の 3PN の Fokker ラグランジアン（$G^1$–$G^4$）は，次元正則化の極とずらしを含めて，文献の運動方程式（式 (339)）と全次数で一致した．自由な定数はゲージ定数 $r'_1,r'_2$ に対応する $\beta_1,\beta_2$ だけである．

## 18. 次の手順

済んだもの：2 体の 3PN の全部の部分（$G^1$–$G^4$）と，その運動方程式での照合（§14，§17）；検査の検出力の測定（§15）；結果の保管庫；自動生成の計算系（§16，静的な部分）と任意のループ数の還元（§16.1）．

1. **自動生成の計算系の時間微分**（速度・加速度に依存する項）．§12 の 3PN の結果 (12.7) と §8，§9 の結果を再現することを受入条件にする．3 体の項の計算の土台になる．
2. **3 体の項**．$G^2$ の 3 体項（3PN），$G^3$，$G^4$ の 3 体項．外点が 3 個の積分は 2 点積分の還元（§16.1）に乗らないので，積分で定義された関数として誤差評価つきで数値評価する．
3. 3 体の 3PN の運動方程式（次数低下），保存量，Pythagoras の 3 体問題の軌道の図．

Pythagoras の 3 体問題の長時間積分（Newton・1PN・2PN と，2 体の 3PN 項だけを加えた近似）は [`pyth_long.md`](pyth_long.md) にある．3 体に固有の 3PN の項（上の 2.）はそこでも使っていない．

## 19. 3 体の項に向けて：$G^2$ の 3 点積分の閉じた形

§18 の 2.（3 体の項）の最初の部分として，$G^2$ の $m_am_bm_c$ の項（頂点の 3 本が別々の粒子）を考える．§8 の 2 体型との違いは，3 本の脚 (8.7) がすべて別の粒子の微分演算子をもつので，**微分をすべて積分の外に出せる**ことである．必要な積分は

$$
T(p,q,s):=\int d^3x\;r_a^p\,r_b^q\,r_c^s
$$

だけで，3PN（頂点の重みと $k$ の勘定は §8.5）では $(p,q,s)=(-1,-1,-1)$，$(1,-1,-1)$，$(3,-1,-1)$，$(1,1,-1)$ とその並べ替えで足りる．

**求め方**（[`tri3pt.py`](pn3_scripts/tri3pt.py)）．$T$ は次の Poisson 方程式を満たす：

$$
\Delta_{y_a}T(p+2,q,s)=(p+2)(p+3)\,T(p,q,s),\qquad \Delta_{y_b}T(p,-1,s)=-4\pi\,\big[r_a^pr_c^s\big]_{\boldsymbol x=\boldsymbol y_b}.
$$

出発点は Fock の関数 $T(-1,-1,-1)=-4\pi\ln S$，$S=r_{ab}+r_{ac}+r_{bc}$（$\Delta_{y_a}\ln S=1/(r_{ab}r_{ac})$）．$T=-4\pi U$，$U=P\ln S+Q$（$P,Q$ は 3 辺の多項式）と置き，3 つの方程式を有理数で厳密に解くと，どれも解が一意に決まる（$x=r_{bc}$，$y=r_{ab}$，$z=r_{ac}$）：

$$
\begin{aligned}
U(1,-1,-1)&=\tfrac16(y^2+z^2-x^2)\ln S+\tfrac1{18}x^2-\tfrac1{18}(y^2+z^2)+\tfrac16x(y+z)-\tfrac16yz,\\
U(3,-1,-1)&=\Big[\tfrac3{40}(x^4+y^4+z^4)-\tfrac3{20}x^2(y^2+z^2)+\tfrac1{20}y^2z^2\Big]\ln S
-\tfrac{21}{400}(x^4+y^4+z^4)+\tfrac{21}{200}x^2(y^2+z^2)-\tfrac1{600}y^2z^2\\
&\quad-\tfrac3{40}x^3(y+z)+\tfrac18x(y^3+z^3)+\tfrac3{40}xyz(x+y+z)-\tfrac3{40}yz(y^2+z^2),\\
U(1,1,-1)&=\Big[-\tfrac1{40}(x^4+z^4)+\tfrac1{60}y^2(x^2+z^2)+\tfrac1{20}x^2z^2+\tfrac1{120}y^4\Big]\ln S
+\tfrac7{400}(x^4+z^4)-\tfrac7{200}x^2z^2-\tfrac{31}{1800}y^2(x^2+z^2)-\tfrac1{3600}y^4\\
&\quad+(\text{4 次の多項式．全項は tri3pt.py の出力}).
\end{aligned}
$$

**検査**（[`tri3pt_check.py`](pn3_scripts/tri3pt_check.py)）．収束する 3 階・4 階の微分（例：$\partial_{y_a^0}\,\partial_{y_b^i}\partial_{y_c^i}T(1,-1,-1)=\int(-n_a^0)(\boldsymbol n_b\cdot\boldsymbol n_c)/(r_b^2r_c^2)$）を 3 次元の数値積分（`kint.py`）と比べ，3 つの関数すべてで 12 桁一致した．

**赤外発散**．$T(-1,-1,-1)$ 自体は無限遠で対数発散し，閉じた形は定数を除いて決まる（次元正則化では極と定数）．その定数 $\kappa$ は上の Poisson 方程式を通して $U(1,-1,-1)$ に $\frac\kappa6(y^2+z^2-x^2)$ などの多項式として伝わる．これらの多項式は粒子の座標の多項式なので，Lagrangian では速度・加速度の多項式（極の留数と同じ形）として現れる．§8.9 の極の構造（$-\frac{11}3[M(\sum m_a\boldsymbol a_a)^2-\sum m_a^3a_a^2]$）から，3 体の極の留数は $-\frac{22}3\sum_am_a\sum_{b<c;\,b,c\neq a}m_bm_c\,\boldsymbol a_b\cdot\boldsymbol a_c$ になるはずで，これが組み立ての検査になる．

**次の手順**．(8.6)–(8.8) の 3 本の脚をそれぞれ別の粒子に割り当て，微分演算子を上の $T$ に作用させて頂点の寄与を組み立てる．これに粒子 $a$ の質点の作用の $h$ について 2 次の部分（$h_bh_c$，粒子位置での値なので積分は不要）を加える．受入検査は (i) 2PN の次数で [`fokker_2pn.md`](fokker_2pn.md) の $G^2$ の 3 体項と Euler–Lagrange 式が一致すること，(ii) 3PN で Lorentz 不変性 (13.2)，(iii) 極の留数が上の予言と一致すること．
