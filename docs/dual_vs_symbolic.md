# dual 数と，記号微分から生成した式の比較

1PN（EIH）の加速度の変分を，dual 数で求める方法と，記号微分で先に式を導いて Rust のコードにする方法とで比べた記録（2026-12-10）．
結論：**2 つの方法は倍精度の丸め誤差の範囲で同じ値を出し，速さは dual 数のほうが約 2 割速い．計算は dual 数のままとする．**

再現：`./target/release/pyth_lc --bench-eih 1`（生成は [`lc_scripts/gen_eih_var.py`](lc_scripts/gen_eih_var.py)，式の定義は [`lc_regularization.md`](lc_regularization.md) の §4，§9）．

## 1. 求めたいもの

加速度 $\boldsymbol a(\boldsymbol x,\boldsymbol v)$ に対して，初期値のずれ $(\delta\boldsymbol x,\delta\boldsymbol v)$ が生む加速度のずれ（変分方程式の右辺）：

$$\delta\boldsymbol a=\frac{\partial\boldsymbol a}{\partial\boldsymbol x}\,\delta\boldsymbol x+\frac{\partial\boldsymbol a}{\partial\boldsymbol v}\,\delta\boldsymbol v. \tag{1}$$

地図の計算では，質量 3 の初期位置 $(x_3,y_3)$ についての 2 方向の変分 $\delta_1,\delta_2$ を同時に求める．

## 2. 実測

### 2.1 値（同じ状態での抜粋．全 18 成分で差の最大は $2.8\times10^{-14}$）

| 成分 | dual 数 | 生成した式 | 差 |
|---|---|---|---|
| $a_{1x}$ | 5.698807967978904 | 5.698807967978903 | 8.9e-16 |
| $\delta_1a_{1x}$ | −14.82660346107672 | −14.82660346107672 | 8.9e-15 |
| $\delta_2a_{1y}$ | −73.01658665170994 | −73.01658665170991 | 2.8e-14 |
| $a_{2x}$ | −44.41414830660416 | −44.41414830660415 | 7.1e-15 |
| $\delta_2a_{2x}$ | 43.68416284335367 | 43.68416284335366 | 7.1e-15 |
| $a_{3x}$ | 32.41753778253054 | 32.41753778253054 | 0 |
| $\delta_2a_{3y}$ | 35.63326144069474 | 35.63326144069472 | 1.4e-14 |

### 2.2 ランダムな 1 万通りの状態での相対差

| 量 | 最大 | 平均 |
|---|---|---|
| 加速度 | 1.1e-15 | — |
| 変分 | 2.5e-15 | 1.2e-16 |

### 2.3 速さ（EIH の加速度 1 回あたり，f64，1 コア）

| 方法 | 時間 | 「値だけ」との比 |
|---|---|---|
| 値だけ（変分なし） | 111 ns | 1 |
| dual 数 | 473 ns | 4.3 |
| 生成した式（共通部分式 863 個） | 564 ns | 5.1 |

## 3. dual 数がやっていること

$\varepsilon^2=0$ となる記号 $\varepsilon$ を使い，すべての量を $u+\varepsilon\,\delta u$ の形で持つ．

$$f(u+\varepsilon\,\delta u)=f(u)+\varepsilon\,f'(u)\,\delta u \tag{2}$$

なので，$\varepsilon$ の係数がそのまま変分になる．四則と平方根の規則：

$$\begin{aligned}
(u,\delta u)+(w,\delta w)&=(u+w,\ \delta u+\delta w),\\
(u,\delta u)\cdot(w,\delta w)&=(uw,\ u\,\delta w+w\,\delta u),\\
1/(u,\delta u)&=(q,\ -q^2\,\delta u),\qquad q=1/u,\\
\sqrt{(u,\delta u)}&=(s,\ \delta u/(2s)),\qquad s=\sqrt u.
\end{aligned} \tag{3}$$

変分の側は，値の側で作った $q$ や $s$ を使い回す．これが中間結果の共有である．

## 4. 手間の上限

変分の方向が $p$ 本のとき（ここでは $p=2$），(3) から演算 1 つあたりの手間は次のとおり．

| 演算 | 値だけ | dual 数 | $p=2$ のとき |
|---|---|---|---|
| 和 | 足し算 1 | 足し算 $1+p$ | 3 倍 |
| 積 | 掛け算 1 | 掛け算 $1+2p$，足し算 $p$ | 5 倍 |
| 逆数 | 割り算 1 | 割り算 1，掛け算 $1+p$ | 割り算は増えない |
| 平方根 | 平方根 1 | 平方根 1，割り算 1，掛け算 $p$ | 平方根は増えない |

したがって，どんな式でも

$$3\ \lesssim\ \frac{\text{dual 数の手間}}{\text{値だけの手間}}\ \lesssim\ 5\qquad(p=2) \tag{4}$$

に収まる．実測の 4.3 倍はこの範囲にある．

## 5. 記号微分で項が膨らむ仕組み

$k$ 個の因子の積 $f=f_1f_2\cdots f_k$ の記号微分は

$$\delta f=\delta f_1\,f_2\cdots f_k+f_1\,\delta f_2\cdots f_k+\cdots+f_1f_2\cdots\delta f_k \tag{5}$$

で，$k$ 項 × $k$ 因子，掛け算は約 $k^2$ 回になる．dual 数は左から順に積を作る：

$$g_1=f_1,\quad \delta g_1=\delta f_1;\qquad g_j=g_{j-1}f_j,\quad \delta g_j=g_{j-1}\,\delta f_j+\delta g_{j-1}\,f_j, \tag{6}$$

掛け算は方向 1 本あたり $3(k-1)$ 回で済む．合成関数でも同じことが起こる：

$$\delta\big[f(g(h(x)))\big]=f'\big(g(h(x))\big)\,g'\big(h(x)\big)\,h'(x)\,\delta x. \tag{7}$$

記号微分の式には $g(h(x))$ や $h(x)$ が何度も現れ，和や積の中に展開されて散らばる．

## 6. EIH の式での例

1PN の加速度の 1 項（$\boldsymbol d=\boldsymbol x_i-\boldsymbol x_j$，$r=|\boldsymbol d|$，$\boldsymbol n=\boldsymbol d/r$）：

$$\boldsymbol a_i\ni\frac{m_j}{r^2}\,B\,\boldsymbol n,\qquad
B=-v_i^2-2v_j^2+4\,\boldsymbol v_i\!\cdot\!\boldsymbol v_j+\tfrac32(\boldsymbol n\!\cdot\!\boldsymbol v_j)^2+\frac{5m_i+4m_j}{r}+m_k(\cdots). \tag{8}$$

これを記号で微分すると

$$\delta\boldsymbol a_i\ni m_j\Big[\delta\!\Big(\frac1{r^2}\Big)B\,\boldsymbol n+\frac1{r^2}\,\delta B\,\boldsymbol n+\frac1{r^2}\,B\,\delta\boldsymbol n\Big], \tag{9}$$

$$\delta\!\Big(\frac1{r^2}\Big)=-\frac{2\,\boldsymbol d\!\cdot\!\delta\boldsymbol d}{r^4},\qquad
\delta\boldsymbol n=\frac{\delta\boldsymbol d}{r}-\frac{\boldsymbol d\,(\boldsymbol d\!\cdot\!\delta\boldsymbol d)}{r^3}, \tag{10}$$

$$\delta B=\cdots+3(\boldsymbol n\!\cdot\!\boldsymbol v_j)\big(\delta\boldsymbol n\!\cdot\!\boldsymbol v_j+\boldsymbol n\!\cdot\!\delta\boldsymbol v_j\big)-(5m_i+4m_j)\frac{\boldsymbol d\!\cdot\!\delta\boldsymbol d}{r^3}+\cdots. \tag{11}$$

$\delta\boldsymbol n$ の式が $\delta B$ の中にも外にも入り，$r$ のべき（$1/r^3$，$1/r^4$ など）が別々の形で現れる．
共通部分式のくくり出し（cse）はその一部をまとめるが，展開された後の式から元の計算順序を完全には復元できない．

dual 数では，$r$，$1/r$，$\boldsymbol n$，$B$ を一度ずつ作り，そのたびに変分も更新するだけである．$\delta\boldsymbol n$ は 1 回だけ計算され，$B$ にも最後の積にも同じものが使われる．

## 7. まとめ

- dual 数：手間は値だけの計算の 3〜5 倍以内（(4)．式の形によらない）．実測 4.3 倍．
- 生成した式：理想的に整理できれば同じ手間になるはずだが，機械的な微分とくくり出しではそこに届かず，実測 5.1 倍．
- 式を先に導出して得をするのは，対称性などを手で使って項を消せる場合に限られる．
- 生成した式は，dual 数の結果を独立に確かめる検査として残す（単体テスト `eih_variations_equal_dual_numbers`）．

注意：生成した式の演算の数（掛け算，割り算，平方根）は数えていない．§5，§6 の「くくり出しが不完全」は式の形からの推定である．
コンパイラ側の要因（dual 数は 3 つの数の組の同じ形の演算で SIMD にまとめやすい，生成した式は一時変数が多くレジスタに収まらない）も考えられるが，これも測っていない．
