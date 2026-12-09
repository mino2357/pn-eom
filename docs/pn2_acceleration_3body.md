# 3 体の加速度：ニュートン，1PN，2PN（略さない式）

調和ゲージの 2PN ラグランジアン（[`fokker_2pn.md`](fokker_2pn.md) の式 (5.1)–(6.3)）から，一般化された Euler–Lagrange 方程式とオーダー縮約で導いた 3 体の加速度を，省略記号を使わずに書く．

$$\boldsymbol a_a=\boldsymbol a_a^{\rm N}+\frac{1}{c^{2}}\,\boldsymbol a_a^{(1)}+\frac{1}{c^{4}}\,\boldsymbol a_a^{(2)}\qquad(a=1,2,3)$$

使う記号は次のものだけである．

- $\boldsymbol x_a$，$\boldsymbol v_a$，$m_a$：天体 $a$ の位置，速度，質量．$G$：重力定数．$c$：光速．
- $r_{ab}=|\boldsymbol x_a-\boldsymbol x_b|$，$\boldsymbol n_{ab}=(\boldsymbol x_a-\boldsymbol x_b)/r_{ab}$（$\boldsymbol n_{ba}=-\boldsymbol n_{ab}$）．$v_a^{2}=\boldsymbol v_a\!\cdot\!\boldsymbol v_a$，$v_a^{4}=(v_a^{2})^{2}$．

各次数の加速度は，下に並べた式（ブロック）の**総和**である．1 つのブロックは「質量の積 × [ 係数 ] × ベクトル」の形で，係数は角括弧の中の項の和である．ブロックへの分け方は項を並べる順序だけの問題で，式の省略や置き換えはしていない．

項の数（天体 1 つあたり）：ニュートン 2 項，1PN 30 項，2PN 1558 項．

導出：[`pn2_scripts/acc3/gen_acc3.py`](pn2_scripts/acc3/gen_acc3.py) が作る FORM のプログラム（有理数の厳密な計算）．検査：[`pn2_scripts/acc3/acc3_check.py`](pn2_scripts/acc3/acc3_check.py)（[`../sims/three_body/pn3.py`](../sims/three_body/pn3.py) の加速度との数値比較）．天体 2，3 の式は，天体 1 の式で添字を $1\to2\to3\to1$ と順に入れ替えたものである．

注意：2PN の $G^{3}$ の項のうち 3 体が同時に関わる静的な部分は，数値積分への当てはめで同定した式（`fokker_2pn.md` 式 (6.3)）に基づく．

## 天体 1

### ニュートン：$\boldsymbol a_1^{\rm N}$

$\boldsymbol a_1^{\rm N}$ は次のブロックの和：

$$
\begin{aligned}
G\,m_{2}\,\Big[\,&-\frac{1}{r_{12}^{2}}\,\Big]\,\boldsymbol{n}_{12}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{3}\,\Big[\,&-\frac{1}{r_{13}^{2}}\,\Big]\,\boldsymbol{n}_{13}
\end{aligned}
$$

### 1PN：$\boldsymbol a_1^{(1)}$

$\boldsymbol a_1^{(1)}$ は次のブロックの和：

$$
\begin{aligned}
G\,m_{2}\,\Big[\,&\frac{3\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}}{2\,r_{12}^{2}} -\frac{v_{1}^{2}}{r_{12}^{2}} +\frac{4\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{2}}\\
&-\frac{2\,v_{2}^{2}}{r_{12}^{2}}\,\Big]\,\boldsymbol{n}_{12}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{3}\,\Big[\,&\frac{3\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}}{2\,r_{13}^{2}} -\frac{v_{1}^{2}}{r_{13}^{2}} +\frac{4\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}}\\
&-\frac{2\,v_{3}^{2}}{r_{13}^{2}}\,\Big]\,\boldsymbol{n}_{13}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{2}\,\Big[\,&\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}} -\frac{3\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{2}}\,\Big]\,\boldsymbol{v}_{1}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{3}\,\Big[\,&\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{2}} -\frac{3\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}}\,\Big]\,\boldsymbol{v}_{1}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{2}\,\Big[\,&-\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}} +\frac{3\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{2}}\,\Big]\,\boldsymbol{v}_{2}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{3}\,\Big[\,&-\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{2}} +\frac{3\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}}\,\Big]\,\boldsymbol{v}_{3}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}\,m_{2}\,\Big[\,&\frac{5}{r_{12}^{3}}\,\Big]\,\boldsymbol{n}_{12}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}^{2}\,\Big[\,&\frac{4}{r_{12}^{3}}\,\Big]\,\boldsymbol{n}_{12}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}\,m_{3}\,\Big[\,&\frac{4}{r_{12}^{2}\,r_{13}} +\frac{5}{4\,r_{12}^{2}\,r_{23}} -\frac{r_{13}^{2}}{4\,r_{12}^{2}\,r_{23}^{3}}\\
&+\frac{15}{4\,r_{23}^{3}} -\frac{7\,r_{12}}{2\,r_{13}\,r_{23}^{3}}\,\Big]\,\boldsymbol{n}_{12}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}\,m_{3}\,\Big[\,&\frac{5}{r_{13}^{3}}\,\Big]\,\boldsymbol{n}_{13}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}\,m_{3}\,\Big[\,&\frac{4}{r_{12}\,r_{13}^{2}} -\frac{7\,r_{13}}{2\,r_{12}\,r_{23}^{3}} +\frac{5}{4\,r_{13}^{2}\,r_{23}}\\
&+\frac{15}{4\,r_{23}^{3}} -\frac{r_{12}^{2}}{4\,r_{13}^{2}\,r_{23}^{3}}\,\Big]\,\boldsymbol{n}_{13}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}^{2}\,\Big[\,&\frac{4}{r_{13}^{3}}\,\Big]\,\boldsymbol{n}_{13}
\end{aligned}
$$

### 2PN：$\boldsymbol a_1^{(2)}$

$\boldsymbol a_1^{(2)}$ は次のブロックの和：

$$
\begin{aligned}
G\,m_{2}\,\Big[\,&\frac{3\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,v_{1}^{2}}{2\,r_{12}^{2}} -\frac{6\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{2}} +\frac{9\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,v_{2}^{2}}{2\,r_{12}^{2}}\\
&-\frac{15\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{4}}{8\,r_{12}^{2}} +\frac{4\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,v_{2}^{2}}{r_{12}^{2}} -\frac{2\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{12}^{2}}\\
&-\frac{2\,v_{2}^{4}}{r_{12}^{2}}\,\Big]\,\boldsymbol{n}_{12}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{3}\,\Big[\,&\frac{3\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,v_{1}^{2}}{2\,r_{13}^{2}} -\frac{6\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}} +\frac{9\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,v_{3}^{2}}{2\,r_{13}^{2}}\\
&-\frac{15\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{4}}{8\,r_{13}^{2}} +\frac{4\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,v_{3}^{2}}{r_{13}^{2}} -\frac{2\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{13}^{2}}\\
&-\frac{2\,v_{3}^{4}}{r_{13}^{2}}\,\Big]\,\boldsymbol{n}_{13}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{2}\,\Big[\,&-\frac{6\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{12}^{2}} -\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{2}} +\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,v_{2}^{2}}{r_{12}^{2}}\\
&+\frac{(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,v_{1}^{2}}{r_{12}^{2}} +\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{2}} -\frac{5\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,v_{2}^{2}}{r_{12}^{2}}\\
&+\frac{9\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{3}}{2\,r_{12}^{2}}\,\Big]\,\boldsymbol{v}_{1}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{3}\,\Big[\,&-\frac{6\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{13}^{2}} -\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}} +\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,v_{3}^{2}}{r_{13}^{2}}\\
&+\frac{(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,v_{1}^{2}}{r_{13}^{2}} +\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}} -\frac{5\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,v_{3}^{2}}{r_{13}^{2}}\\
&+\frac{9\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{3}}{2\,r_{13}^{2}}\,\Big]\,\boldsymbol{v}_{1}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{2}\,\Big[\,&\frac{6\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{12}^{2}} +\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{2}} -\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,v_{2}^{2}}{r_{12}^{2}}\\
&-\frac{(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,v_{1}^{2}}{r_{12}^{2}} -\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{2}} +\frac{5\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,v_{2}^{2}}{r_{12}^{2}}\\
&-\frac{9\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{3}}{2\,r_{12}^{2}}\,\Big]\,\boldsymbol{v}_{2}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{3}\,\Big[\,&\frac{6\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{13}^{2}} +\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}} -\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,v_{3}^{2}}{r_{13}^{2}}\\
&-\frac{(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,v_{1}^{2}}{r_{13}^{2}} -\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}} +\frac{5\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,v_{3}^{2}}{r_{13}^{2}}\\
&-\frac{9\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{3}}{2\,r_{13}^{2}}\,\Big]\,\boldsymbol{v}_{3}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}\,m_{2}\,\Big[\,&-\frac{39\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{3}} +\frac{39\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})^{2}}{2\,r_{12}^{3}} +\frac{17\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}}{2\,r_{12}^{3}}\\
&-\frac{15\,v_{1}^{2}}{4\,r_{12}^{3}} -\frac{5\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{2\,r_{12}^{3}} +\frac{5\,v_{2}^{2}}{4\,r_{12}^{3}}\,\Big]\,\boldsymbol{n}_{12}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}^{2}\,\Big[\,&-\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{3}} +\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{12}^{3}} -\frac{6\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{12}^{3}}\\
&-\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{3}} +\frac{4\,v_{2}^{2}}{r_{12}^{3}}\,\Big]\,\boldsymbol{n}_{12}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}\,m_{3}\,\Big[\,&\frac{2\,v_{1}^{2}\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,v_{2}^{2}\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{3}^{2}\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{2\,v_{1}^{2}\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,v_{2}^{2}\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{3}^{2}\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}}{(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,v_{1}^{2}}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{64\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{1}^{2}\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{2}^{2}\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{3}^{2}\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{1}^{2}\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{2}^{2}\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,v_{3}^{2}\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{48\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{48\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{48\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{24\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,v_{1}^{2}\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{2\,v_{2}^{2}\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{3}^{2}\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{64\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{2\,v_{1}^{2}\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{2\,v_{2}^{2}\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{3}^{2}\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{3}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{3}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{3}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{v_{1}^{2}\,r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{v_{2}^{2}\,r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{v_{3}^{2}\,r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{v_{1}^{2}\,r_{13}^{2}}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{v_{2}^{2}\,r_{13}^{2}}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{v_{3}^{2}\,r_{13}^{2}}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{12\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{12\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{v_{1}^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{5\,v_{2}^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{3\,v_{3}^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,v_{1}^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,v_{2}^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,v_{3}^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{5\,v_{1}^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{5\,v_{2}^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{40\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{5\,v_{3}^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{12\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{6\,v_{1}^{2}\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{32\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,v_{2}^{2}\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{32\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{14\,v_{3}^{2}\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,v_{2}^{2}\,r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,v_{3}^{2}\,r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}^{2}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{24\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}^{2}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{12\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}\,r_{13}^{2}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{12\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}\,r_{13}^{2}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{12\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}\,r_{13}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}\,r_{13}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}\,r_{13}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}\,r_{13}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}\,r_{13}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}\,r_{13}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{3}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{12\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{3}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{12\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{3}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{12\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{12\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{v_{1}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})} -\frac{5\,v_{2}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{3\,v_{3}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{4\,v_{2}^{2}\,r_{12}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{4\,v_{3}^{2}\,r_{12}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{24\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}^{2}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{24\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}^{2}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{12\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}\,r_{13}^{2}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{12\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}\,r_{13}^{2}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}\,r_{13}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}\,r_{13}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}\,r_{13}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}\,r_{13}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}\,r_{13}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}\,r_{13}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{3}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{12\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{3}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{12\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{3}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{6\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{12}^{2}\,r_{13}} -\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{12}^{2}\,r_{13}}\\
&-\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{2}\,r_{13}} +\frac{8\,v_{2}^{2}}{r_{12}^{2}\,r_{13}} -\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}^{2}\,r_{13}}\\
&+\frac{4\,v_{3}^{2}}{r_{12}^{2}\,r_{13}} -\frac{21\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}}{8\,r_{12}^{2}\,r_{23}} +\frac{v_{1}^{2}}{4\,r_{12}^{2}\,r_{23}}\\
&-\frac{5\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{2}\,r_{23}} -\frac{2\,v_{2}^{2}}{r_{12}^{2}\,r_{23}} -\frac{5\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}^{2}\,r_{23}}\\
&+\frac{3\,v_{3}^{2}}{2\,r_{12}^{2}\,r_{23}} +\frac{9\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}}{8\,r_{12}^{2}\,r_{23}^{3}} -\frac{7\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}^{2}}{8\,r_{12}^{2}\,r_{23}^{3}}\\
&-\frac{v_{1}^{2}\,r_{13}^{2}}{4\,r_{12}^{2}\,r_{23}^{3}} +\frac{(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{2}\,r_{23}^{3}} -\frac{v_{2}^{2}\,r_{13}^{2}}{r_{12}^{2}\,r_{23}^{3}}\\
&+\frac{(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{12}^{2}\,r_{23}^{3}} -\frac{v_{3}^{2}\,r_{13}^{2}}{2\,r_{12}^{2}\,r_{23}^{3}} +\frac{3\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}^{4}}{8\,r_{12}^{2}\,r_{23}^{5}}\\
&+\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,r_{23}^{3}} -\frac{3\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{4\,r_{12}\,r_{23}^{3}} -\frac{13\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{4\,r_{12}\,r_{23}^{3}}\\
&-\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,r_{23}^{3}} +\frac{13\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{4\,r_{12}\,r_{23}^{3}} -\frac{3\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{4\,r_{12}\,r_{23}^{5}}\\
&+\frac{3\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{3}}{4\,r_{12}\,r_{23}^{5}} -\frac{3\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{3}}{4\,r_{12}\,r_{23}^{5}} +\frac{19\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{4\,r_{23}^{3}}\\
&-\frac{41\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}}{8\,r_{23}^{3}} -\frac{19\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}}{8\,r_{23}^{3}} -\frac{v_{1}^{2}}{4\,r_{23}^{3}}\\
&-\frac{5\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{3}} -\frac{2\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{3}} +\frac{155\,v_{2}^{2}}{16\,r_{23}^{3}}\\
&-\frac{115\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{8\,r_{23}^{3}} +\frac{131\,v_{3}^{2}}{16\,r_{23}^{3}} -\frac{3\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{4\,r_{23}^{5}}\\
&+\frac{3\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}}{4\,r_{23}^{5}} +\frac{3\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}^{2}}{8\,r_{23}^{5}} -\frac{6\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{5}}\\
&+\frac{6\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{5}} -\frac{9\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{8\,r_{23}^{5}} +\frac{57\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}}{16\,r_{23}^{5}}\\
&-\frac{129\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}^{2}}{16\,r_{23}^{5}} -\frac{3\,v_{2}^{2}\,r_{13}^{2}}{16\,r_{23}^{5}} +\frac{3\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{8\,r_{23}^{5}}\\
&-\frac{3\,v_{3}^{2}\,r_{13}^{2}}{16\,r_{23}^{5}} -\frac{15\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{4}}{8\,r_{23}^{7}} +\frac{15\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{4}}{16\,r_{23}^{7}}\\
&+\frac{15\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}^{4}}{16\,r_{23}^{7}} -\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,r_{23}^{3}} +\frac{21\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}}{4\,r_{13}\,r_{23}^{3}}\\
&+\frac{v_{1}^{2}\,r_{12}}{2\,r_{13}\,r_{23}^{3}} +\frac{6\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,r_{23}^{3}} -\frac{7\,v_{2}^{2}\,r_{12}}{r_{13}\,r_{23}^{3}}\\
&+\frac{14\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,r_{23}^{3}} -\frac{10\,v_{3}^{2}\,r_{12}}{r_{13}\,r_{23}^{3}} +\frac{6\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}\,r_{13}}{r_{23}^{5}}\\
&+\frac{75\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{8\,r_{23}^{5}} -\frac{123\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{8\,r_{23}^{5}} -\frac{6\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}\,r_{13}}{r_{23}^{5}}\\
&+\frac{15\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{8\,r_{23}^{5}} +\frac{123\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{8\,r_{23}^{5}} +\frac{6\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{5}}\\
&-\frac{6\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{5}} -\frac{33\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{2\,r_{23}^{5}} +\frac{21\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}\,r_{13}}{4\,r_{23}^{5}}\\
&+\frac{33\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}\,r_{13}}{2\,r_{23}^{5}} +\frac{45\,v_{2}^{2}\,r_{12}\,r_{13}}{8\,r_{23}^{5}} -\frac{45\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{4\,r_{23}^{5}}\\
&+\frac{45\,v_{3}^{2}\,r_{12}\,r_{13}}{8\,r_{23}^{5}} -\frac{15\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}^{3}}{8\,r_{23}^{7}} +\frac{15\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}^{3}}{8\,r_{23}^{7}}\\
&+\frac{15\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}^{3}}{8\,r_{23}^{7}} -\frac{15\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}^{3}}{8\,r_{23}^{7}} +\frac{225\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}^{3}}{4\,r_{23}^{7}}\\
&-\frac{225\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}\,r_{13}^{3}}{8\,r_{23}^{7}} -\frac{225\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}\,r_{13}^{3}}{8\,r_{23}^{7}} +\frac{117\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{8\,r_{23}^{5}}\\
&-\frac{6\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{23}^{5}} -\frac{21\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{2\,r_{23}^{5}} +\frac{33\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{2\,r_{23}^{5}}\\
&-\frac{207\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{2}}{16\,r_{23}^{5}} +\frac{6\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{23}^{5}} -\frac{33\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{2\,r_{23}^{5}}\\
&-\frac{117\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}}{16\,r_{23}^{5}} -\frac{87\,v_{2}^{2}\,r_{12}^{2}}{16\,r_{23}^{5}} +\frac{87\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{8\,r_{23}^{5}}\\
&-\frac{87\,v_{3}^{2}\,r_{12}^{2}}{16\,r_{23}^{5}} -\frac{15\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}\,r_{13}^{2}}{8\,r_{23}^{7}} +\frac{225\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}\,r_{13}^{2}}{4\,r_{23}^{7}}\\
&-\frac{225\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}\,r_{13}^{2}}{4\,r_{23}^{7}} +\frac{15\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{2}\,r_{13}^{2}}{16\,r_{23}^{7}} -\frac{225\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}\,r_{13}^{2}}{4\,r_{23}^{7}}\\
&+\frac{225\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}\,r_{13}^{2}}{4\,r_{23}^{7}} +\frac{15\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}\,r_{13}^{2}}{16\,r_{23}^{7}} -\frac{435\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}\,r_{13}^{2}}{8\,r_{23}^{7}}\\
&+\frac{435\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{2}\,r_{13}^{2}}{16\,r_{23}^{7}} +\frac{435\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}\,r_{13}^{2}}{16\,r_{23}^{7}} +\frac{21\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{3}}{4\,r_{13}\,r_{23}^{5}}\\
&+\frac{225\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}\,r_{13}}{4\,r_{23}^{7}} -\frac{435\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{3}\,r_{13}}{8\,r_{23}^{7}} +\frac{435\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}\,r_{13}}{8\,r_{23}^{7}}\\
&-\frac{225\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{3}\,r_{13}}{8\,r_{23}^{7}} +\frac{435\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{3}\,r_{13}}{8\,r_{23}^{7}} -\frac{435\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}\,r_{13}}{8\,r_{23}^{7}}\\
&-\frac{225\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{3}\,r_{13}}{8\,r_{23}^{7}} -\frac{435\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{4}}{8\,r_{23}^{7}} +\frac{435\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{4}}{16\,r_{23}^{7}}\\
&+\frac{435\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{4}}{16\,r_{23}^{7}}\,\Big]\,\boldsymbol{n}_{12}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}\,m_{3}\,\Big[\,&-\frac{39\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{3}} +\frac{39\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})^{2}}{2\,r_{13}^{3}} +\frac{17\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}}{2\,r_{13}^{3}}\\
&-\frac{15\,v_{1}^{2}}{4\,r_{13}^{3}} -\frac{5\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})}{2\,r_{13}^{3}} +\frac{5\,v_{3}^{2}}{4\,r_{13}^{3}}\,\Big]\,\boldsymbol{n}_{13}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}\,m_{3}\,\Big[\,&\frac{2\,v_{1}^{2}\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,v_{2}^{2}\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{3}^{2}\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{2\,v_{1}^{2}\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,v_{2}^{2}\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{3}^{2}\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,v_{1}^{2}}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{48\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{48\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{48\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{1}^{2}\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{2}^{2}\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{3}^{2}\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{24\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{3}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{3}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}^{3}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{2\,v_{1}^{2}\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{2\,v_{2}^{2}\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{3}^{2}\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{64\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{1}^{2}\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{2}^{2}\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{3}^{2}\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{64\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{1}^{2}\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{2}^{2}\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,v_{3}^{2}\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{2}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,v_{1}^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,v_{2}^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{4\,v_{3}^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{12\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{6\,v_{1}^{2}\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{32\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{14\,v_{2}^{2}\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{32\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,v_{3}^{2}\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{12\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{12\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{v_{1}^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{3\,v_{2}^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{5\,v_{3}^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{5\,v_{1}^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{5\,v_{2}^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{40\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{5\,v_{3}^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,v_{2}^{2}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,v_{3}^{2}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{12\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{3}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{12\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{3}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{12\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}^{3}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{v_{1}^{2}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{v_{2}^{2}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{v_{3}^{2}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}^{2}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}^{2}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}\,r_{13}^{2}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}^{2}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}\,r_{13}^{2}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}^{2}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{v_{1}^{2}\,r_{12}^{2}}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{v_{2}^{2}\,r_{12}^{2}}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{v_{3}^{2}\,r_{12}^{2}}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}\,r_{13}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}\,r_{13}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{12\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{2}\,r_{13}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{12\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}\,r_{13}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{12\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{12\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{v_{1}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})} -\frac{3\,v_{2}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{5\,v_{3}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{4\,v_{2}^{2}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{4\,v_{3}^{2}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{24\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{24\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{3}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{12\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{3}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{12\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}^{3}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}^{2}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}^{2}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}\,r_{13}^{2}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}^{2}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}\,r_{13}^{2}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}^{2}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}\,r_{13}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}\,r_{13}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{12\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{2}\,r_{13}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{12\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}\,r_{13}}{r_{23}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{12}\,r_{13}^{2}} -\frac{6\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{12}\,r_{13}^{2}}\\
&-\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,r_{13}^{2}} +\frac{4\,v_{2}^{2}}{r_{12}\,r_{13}^{2}} -\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,r_{13}^{2}}\\
&+\frac{8\,v_{3}^{2}}{r_{12}\,r_{13}^{2}} -\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,r_{23}^{3}} +\frac{21\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}}{4\,r_{12}\,r_{23}^{3}}\\
&+\frac{v_{1}^{2}\,r_{13}}{2\,r_{12}\,r_{23}^{3}} +\frac{6\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,r_{23}^{3}} -\frac{10\,v_{2}^{2}\,r_{13}}{r_{12}\,r_{23}^{3}}\\
&+\frac{14\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,r_{23}^{3}} -\frac{7\,v_{3}^{2}\,r_{13}}{r_{12}\,r_{23}^{3}} +\frac{21\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}^{3}}{4\,r_{12}\,r_{23}^{5}}\\
&-\frac{21\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}}{8\,r_{13}^{2}\,r_{23}} +\frac{v_{1}^{2}}{4\,r_{13}^{2}\,r_{23}} -\frac{5\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}\,r_{23}}\\
&+\frac{3\,v_{2}^{2}}{2\,r_{13}^{2}\,r_{23}} -\frac{5\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}\,r_{23}} -\frac{2\,v_{3}^{2}}{r_{13}^{2}\,r_{23}}\\
&+\frac{19\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{4\,r_{23}^{3}} -\frac{19\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}}{8\,r_{23}^{3}} -\frac{41\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}}{8\,r_{23}^{3}}\\
&-\frac{v_{1}^{2}}{4\,r_{23}^{3}} -\frac{2\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{3}} -\frac{5\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{3}}\\
&+\frac{131\,v_{2}^{2}}{16\,r_{23}^{3}} -\frac{115\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{8\,r_{23}^{3}} +\frac{155\,v_{3}^{2}}{16\,r_{23}^{3}}\\
&+\frac{6\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{5}} -\frac{6\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{5}} -\frac{33\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{2\,r_{23}^{5}}\\
&+\frac{33\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{2\,r_{23}^{5}} -\frac{21\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{2\,r_{23}^{5}} +\frac{117\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{8\,r_{23}^{5}}\\
&-\frac{117\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}}{16\,r_{23}^{5}} -\frac{207\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}^{2}}{16\,r_{23}^{5}} -\frac{87\,v_{2}^{2}\,r_{13}^{2}}{16\,r_{23}^{5}}\\
&+\frac{87\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{8\,r_{23}^{5}} -\frac{87\,v_{3}^{2}\,r_{13}^{2}}{16\,r_{23}^{5}} -\frac{435\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{4}}{8\,r_{23}^{7}}\\
&+\frac{435\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{4}}{16\,r_{23}^{7}} +\frac{435\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}^{4}}{16\,r_{23}^{7}} +\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,r_{23}^{3}}\\
&+\frac{13\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{4\,r_{13}\,r_{23}^{3}} -\frac{13\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{4\,r_{13}\,r_{23}^{3}} -\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,r_{23}^{3}}\\
&-\frac{3\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{4\,r_{13}\,r_{23}^{3}} -\frac{6\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{5}} +\frac{6\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{5}}\\
&-\frac{6\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{5}} +\frac{6\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{5}} -\frac{33\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{2\,r_{23}^{5}}\\
&+\frac{123\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{8\,r_{23}^{5}} -\frac{123\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{8\,r_{23}^{5}} +\frac{33\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}\,r_{13}}{2\,r_{23}^{5}}\\
&+\frac{15\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{8\,r_{23}^{5}} +\frac{75\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{8\,r_{23}^{5}} +\frac{21\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}\,r_{13}}{4\,r_{23}^{5}}\\
&+\frac{45\,v_{2}^{2}\,r_{12}\,r_{13}}{8\,r_{23}^{5}} -\frac{45\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{4\,r_{23}^{5}} +\frac{45\,v_{3}^{2}\,r_{12}\,r_{13}}{8\,r_{23}^{5}}\\
&-\frac{435\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}^{3}}{8\,r_{23}^{7}} +\frac{435\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}^{3}}{8\,r_{23}^{7}} +\frac{435\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}^{3}}{8\,r_{23}^{7}}\\
&-\frac{435\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}^{3}}{8\,r_{23}^{7}} +\frac{225\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}^{3}}{4\,r_{23}^{7}} -\frac{225\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}\,r_{13}^{3}}{8\,r_{23}^{7}}\\
&-\frac{225\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}\,r_{13}^{3}}{8\,r_{23}^{7}} -\frac{7\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{2}}{8\,r_{13}^{2}\,r_{23}^{3}} +\frac{9\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}}{8\,r_{13}^{2}\,r_{23}^{3}}\\
&-\frac{v_{1}^{2}\,r_{12}^{2}}{4\,r_{13}^{2}\,r_{23}^{3}} +\frac{(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{2}\,r_{23}^{3}} -\frac{v_{2}^{2}\,r_{12}^{2}}{2\,r_{13}^{2}\,r_{23}^{3}}\\
&+\frac{(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{2}\,r_{23}^{3}} -\frac{v_{3}^{2}\,r_{12}^{2}}{r_{13}^{2}\,r_{23}^{3}} +\frac{6\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{5}}\\
&-\frac{6\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{5}} -\frac{9\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{8\,r_{23}^{5}} -\frac{129\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{2}}{16\,r_{23}^{5}}\\
&+\frac{57\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}}{16\,r_{23}^{5}} -\frac{3\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{4\,r_{23}^{5}} +\frac{3\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{2}}{8\,r_{23}^{5}}\\
&+\frac{3\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}}{4\,r_{23}^{5}} -\frac{3\,v_{2}^{2}\,r_{12}^{2}}{16\,r_{23}^{5}} +\frac{3\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{8\,r_{23}^{5}}\\
&-\frac{3\,v_{3}^{2}\,r_{12}^{2}}{16\,r_{23}^{5}} -\frac{435\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}\,r_{13}^{2}}{8\,r_{23}^{7}} +\frac{225\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}\,r_{13}^{2}}{4\,r_{23}^{7}}\\
&-\frac{225\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}\,r_{13}^{2}}{4\,r_{23}^{7}} +\frac{435\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{2}\,r_{13}^{2}}{16\,r_{23}^{7}} -\frac{225\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}\,r_{13}^{2}}{4\,r_{23}^{7}}\\
&+\frac{225\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}\,r_{13}^{2}}{4\,r_{23}^{7}} +\frac{435\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}\,r_{13}^{2}}{16\,r_{23}^{7}} -\frac{15\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}\,r_{13}^{2}}{8\,r_{23}^{7}}\\
&+\frac{15\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{2}\,r_{13}^{2}}{16\,r_{23}^{7}} +\frac{15\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}\,r_{13}^{2}}{16\,r_{23}^{7}} -\frac{3\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{3}}{4\,r_{13}\,r_{23}^{5}}\\
&+\frac{3\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{4\,r_{13}\,r_{23}^{5}} -\frac{3\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{4\,r_{13}\,r_{23}^{5}} +\frac{225\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}\,r_{13}}{4\,r_{23}^{7}}\\
&-\frac{15\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{3}\,r_{13}}{8\,r_{23}^{7}} +\frac{15\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}\,r_{13}}{8\,r_{23}^{7}} -\frac{225\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{3}\,r_{13}}{8\,r_{23}^{7}}\\
&+\frac{15\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{3}\,r_{13}}{8\,r_{23}^{7}} -\frac{15\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}\,r_{13}}{8\,r_{23}^{7}} -\frac{225\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{3}\,r_{13}}{8\,r_{23}^{7}}\\
&+\frac{3\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{4}}{8\,r_{13}^{2}\,r_{23}^{5}} -\frac{15\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{4}}{8\,r_{23}^{7}} +\frac{15\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{4}}{16\,r_{23}^{7}}\\
&+\frac{15\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{4}}{16\,r_{23}^{7}}\,\Big]\,\boldsymbol{n}_{13}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}^{2}\,\Big[\,&-\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{3}} +\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{13}^{3}} -\frac{6\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{13}^{3}}\\
&-\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{3}} +\frac{4\,v_{3}^{2}}{r_{13}^{3}}\,\Big]\,\boldsymbol{n}_{13}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}\,m_{2}\,\Big[\,&-\frac{63\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{4\,r_{12}^{3}} +\frac{55\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{4\,r_{12}^{3}}\,\Big]\,\boldsymbol{v}_{1}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}\,m_{3}\,\Big[\,&-\frac{63\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{4\,r_{13}^{3}} +\frac{55\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{4\,r_{13}^{3}}\,\Big]\,\boldsymbol{v}_{1}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}^{2}\,\Big[\,&-\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{3}} -\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{3}}\,\Big]\,\boldsymbol{v}_{1}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}\,m_{3}\,\Big[\,&-\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{r_{12}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{3}}{r_{12}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{12\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{12\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{3}}{r_{13}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{r_{13}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{r_{12}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{3}}{r_{12}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{3}}{r_{13}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{r_{13}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})} -\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}^{2}\,r_{13}}\\
&-\frac{3\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}\,r_{23}} +\frac{13\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{4\,r_{12}^{2}\,r_{23}} +\frac{(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{2}\,r_{23}^{3}}\\
&-\frac{9\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{4\,r_{12}^{2}\,r_{23}^{3}} -\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,r_{13}^{2}} -\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,r_{23}^{3}}\\
&+\frac{9\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{4\,r_{12}\,r_{23}^{3}} +\frac{13\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{4\,r_{12}\,r_{23}^{3}} +\frac{9\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{4\,r_{12}\,r_{23}^{5}}\\
&-\frac{9\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{3}}{4\,r_{12}\,r_{23}^{5}} -\frac{3\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{2}\,r_{23}} +\frac{13\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{4\,r_{13}^{2}\,r_{23}}\\
&+\frac{(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}^{3}} -\frac{3\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{2\,r_{23}^{3}} -\frac{7\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{4\,r_{23}^{3}}\\
&+\frac{(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}^{3}} -\frac{7\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{4\,r_{23}^{3}} -\frac{3\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{2\,r_{23}^{3}}\\
&-\frac{9\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{4\,r_{23}^{5}} +\frac{9\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{4\,r_{23}^{5}} -\frac{9\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{4\,r_{23}^{5}}\\
&+\frac{9\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{4\,r_{23}^{5}} -\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,r_{23}^{3}} +\frac{13\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{4\,r_{13}\,r_{23}^{3}}\\
&+\frac{9\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{4\,r_{13}\,r_{23}^{3}} +\frac{9\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{4\,r_{23}^{5}} -\frac{9\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{4\,r_{23}^{5}}\\
&-\frac{9\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{4\,r_{23}^{5}} +\frac{9\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{4\,r_{23}^{5}} +\frac{(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{2}\,r_{23}^{3}}\\
&-\frac{9\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{4\,r_{13}^{2}\,r_{23}^{3}} +\frac{9\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{4\,r_{23}^{5}} -\frac{9\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{4\,r_{23}^{5}}\\
&+\frac{9\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{4\,r_{23}^{5}} -\frac{9\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{4\,r_{23}^{5}} -\frac{9\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{3}}{4\,r_{13}\,r_{23}^{5}}\\
&+\frac{9\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{4\,r_{13}\,r_{23}^{5}}\,\Big]\,\boldsymbol{v}_{1}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}^{2}\,\Big[\,&-\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{3}} -\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{3}}\,\Big]\,\boldsymbol{v}_{1}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}\,m_{2}\,\Big[\,&\frac{63\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{4\,r_{12}^{3}} -\frac{55\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{4\,r_{12}^{3}}\,\Big]\,\boldsymbol{v}_{2}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}^{2}\,\Big[\,&\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{3}} +\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{3}}\,\Big]\,\boldsymbol{v}_{2}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}\,m_{3}\,\Big[\,&-\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{r_{12}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{3}}{r_{12}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{48\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{3}}{r_{13}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{r_{13}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{48\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{r_{12}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{3}}{r_{12}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{48\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{3}}{r_{13}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{r_{13}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}\,r_{13}} -\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{2}\,r_{13}}\\
&+\frac{5\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}\,r_{23}} -\frac{21\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{4\,r_{12}^{2}\,r_{23}} -\frac{(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{2}\,r_{23}^{3}}\\
&+\frac{9\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{4\,r_{12}^{2}\,r_{23}^{3}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,r_{13}^{2}} +\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,r_{13}^{2}}\\
&+\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,r_{13}^{2}} +\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,r_{23}^{3}} +\frac{55\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{4\,r_{12}\,r_{23}^{3}}\\
&-\frac{63\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{4\,r_{12}\,r_{23}^{3}} -\frac{9\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{4\,r_{12}\,r_{23}^{5}} +\frac{9\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{3}}{4\,r_{12}\,r_{23}^{5}}\\
&-\frac{3\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}^{3}} -\frac{9\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{3}} +\frac{57\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{4\,r_{23}^{3}}\\
&+\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}^{3}} -\frac{21\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{2\,r_{23}^{3}} +\frac{17\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{2\,r_{23}^{3}}\\
&+\frac{9\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{4\,r_{23}^{5}} -\frac{9\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{4\,r_{23}^{5}} -\frac{45\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{4\,r_{23}^{5}}\\
&+\frac{45\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{4\,r_{23}^{5}} +\frac{21\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{2\,r_{13}\,r_{23}^{3}} -\frac{14\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,r_{23}^{3}}\\
&+\frac{45\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{4\,r_{23}^{5}} -\frac{45\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{4\,r_{23}^{5}} +\frac{27\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{2\,r_{23}^{5}}\\
&-\frac{27\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{2\,r_{23}^{5}} -\frac{27\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{2\,r_{23}^{5}} +\frac{27\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{2\,r_{23}^{5}}\,\Big]\,\boldsymbol{v}_{2}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}\,m_{3}\,\Big[\,&\frac{63\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{4\,r_{13}^{3}} -\frac{55\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{4\,r_{13}^{3}}\,\Big]\,\boldsymbol{v}_{3}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}\,m_{3}\,\Big[\,&\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{r_{12}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{3}}{r_{12}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{48\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{3}}{r_{13}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{r_{13}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{r_{12}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{3}}{r_{12}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{32\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{48\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{32\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{48\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{3}}{r_{13}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{r_{13}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}\,r_{13}} +\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{2}\,r_{13}}\\
&+\frac{4\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}^{2}\,r_{13}} +\frac{8\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,r_{13}^{2}} -\frac{4\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,r_{13}^{2}}\\
&-\frac{14\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,r_{23}^{3}} +\frac{21\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{2\,r_{12}\,r_{23}^{3}} +\frac{5\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{2}\,r_{23}}\\
&-\frac{21\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{4\,r_{13}^{2}\,r_{23}} +\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}^{3}} +\frac{17\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})}{2\,r_{23}^{3}}\\
&-\frac{21\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})}{2\,r_{23}^{3}} -\frac{3\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}^{3}} +\frac{57\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})}{4\,r_{23}^{3}}\\
&-\frac{9\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{3}} +\frac{27\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{2\,r_{23}^{5}} -\frac{27\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{2\,r_{23}^{5}}\\
&+\frac{2\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,r_{23}^{3}} -\frac{63\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{4\,r_{13}\,r_{23}^{3}} +\frac{55\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{4\,r_{13}\,r_{23}^{3}}\\
&-\frac{27\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{2\,r_{23}^{5}} +\frac{27\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{2\,r_{23}^{5}} -\frac{45\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}\,r_{13}}{4\,r_{23}^{5}}\\
&+\frac{45\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}\,r_{13}}{4\,r_{23}^{5}} -\frac{(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{2}\,r_{23}^{3}} +\frac{9\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{4\,r_{13}^{2}\,r_{23}^{3}}\\
&+\frac{45\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{4\,r_{23}^{5}} -\frac{45\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{4\,r_{23}^{5}} -\frac{9\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{4\,r_{23}^{5}}\\
&+\frac{9\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{4\,r_{23}^{5}} +\frac{9\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{3}}{4\,r_{13}\,r_{23}^{5}} -\frac{9\,(\boldsymbol{n}_{12}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{4\,r_{13}\,r_{23}^{5}}\,\Big]\,\boldsymbol{v}_{3}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}^{2}\,\Big[\,&\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{3}} +\frac{2\,(\boldsymbol{n}_{13}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{3}}\,\Big]\,\boldsymbol{v}_{3}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{1}^{2}\,m_{2}\,\Big[\,&-\frac{57}{4\,r_{12}^{4}}\,\Big]\,\boldsymbol{n}_{12}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{1}\,m_{2}^{2}\,\Big[\,&-\frac{69}{2\,r_{12}^{4}}\,\Big]\,\boldsymbol{n}_{12}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{1}\,m_{2}\,m_{3}\,\Big[\,&-\frac{r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{13}^{2}}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{1}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{1}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{r_{12}^{2}}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{11\,r_{13}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{11\,r_{13}^{2}}{r_{12}^{3}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,r_{13}}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,r_{13}^{2}}{r_{12}^{2}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{1}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{10}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{10}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{11\,r_{12}}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,r_{12}}{r_{13}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{6\,r_{12}^{2}}{r_{13}^{3}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{12}^{3}}{r_{13}^{3}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{15}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{1}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})} +\frac{2}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{2\,r_{13}^{2}}{r_{12}^{2}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{2}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{2}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{2\,r_{12}}{r_{13}^{3}\,r_{23}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,r_{12}}{r_{13}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{2\,r_{12}^{3}}{r_{13}^{3}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{6\,r_{23}^{3}}{r_{12}^{4}\,r_{13}^{3}} +\frac{6\,r_{23}^{2}}{r_{12}^{4}\,r_{13}^{2}} +\frac{6\,r_{23}}{r_{12}^{4}\,r_{13}}\\
&-\frac{6}{r_{12}^{4}} +\frac{51\,r_{23}^{2}}{16\,r_{12}^{3}\,r_{13}^{3}} -\frac{15\,r_{23}}{4\,r_{12}^{3}\,r_{13}^{2}}\\
&-\frac{355}{16\,r_{12}^{3}\,r_{13}} -\frac{649}{32\,r_{12}^{3}\,r_{23}} +\frac{r_{13}^{2}}{8\,r_{12}^{3}\,r_{23}^{3}}\\
&-\frac{3\,r_{13}^{4}}{32\,r_{12}^{3}\,r_{23}^{5}} +\frac{45\,r_{23}}{16\,r_{12}^{2}\,r_{13}^{3}} -\frac{121}{8\,r_{12}^{2}\,r_{13}^{2}}\\
&+\frac{23}{2\,r_{12}^{2}\,r_{13}\,r_{23}} -\frac{3\,r_{13}}{2\,r_{12}^{2}\,r_{23}^{3}} +\frac{45\,r_{13}^{3}}{16\,r_{12}^{2}\,r_{23}^{5}}\\
&+\frac{13}{16\,r_{12}\,r_{13}^{3}} -\frac{263}{16\,r_{12}\,r_{23}^{3}} -\frac{21\,r_{13}^{2}}{8\,r_{12}\,r_{23}^{5}}\\
&-\frac{1}{32\,r_{13}^{3}\,r_{23}} -\frac{11}{16\,r_{13}\,r_{23}^{3}} -\frac{87\,r_{13}}{32\,r_{23}^{5}}\\
&+\frac{233\,r_{12}}{16\,r_{13}^{2}\,r_{23}^{3}} -\frac{3\,r_{12}}{32\,r_{23}^{5}} +\frac{63\,r_{12}^{2}}{16\,r_{13}^{3}\,r_{23}^{3}}\\
&+\frac{21\,r_{12}^{2}}{8\,r_{13}\,r_{23}^{5}} +\frac{45\,r_{12}^{3}}{16\,r_{13}^{2}\,r_{23}^{5}} -\frac{87\,r_{12}^{4}}{32\,r_{13}^{3}\,r_{23}^{5}}\,\Big]\,\boldsymbol{n}_{12}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{2}^{3}\,\Big[\,&-\frac{9}{r_{12}^{4}}\,\Big]\,\boldsymbol{n}_{12}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{2}^{2}\,m_{3}\,\Big[\,&\frac{r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{13}^{2}}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{13}^{2}}{r_{12}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{1}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{3}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{r_{12}^{2}}{r_{13}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{13}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{r_{13}^{2}}{r_{12}^{3}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{3}{2\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{3\,r_{13}}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{9\,r_{13}^{2}}{2\,r_{12}^{2}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{1}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{13}^{2}}{r_{12}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{12}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{15}{2\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{3\,r_{12}}{r_{13}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{22\,r_{12}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,r_{12}\,r_{13}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{12\,r_{12}^{2}}{r_{13}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{12}^{3}}{r_{13}\,r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{1}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{1}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})} +\frac{2}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,r_{13}^{2}}{r_{12}^{2}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{6}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{28\,r_{12}}{r_{13}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{6}{r_{12}^{4}}\\
&+\frac{6\,r_{13}}{r_{12}^{4}\,r_{23}} +\frac{6\,r_{13}^{2}}{r_{12}^{4}\,r_{23}^{2}} -\frac{6\,r_{13}^{3}}{r_{12}^{4}\,r_{23}^{3}}\\
&-\frac{r_{23}^{2}}{4\,r_{12}^{3}\,r_{13}^{3}} -\frac{18}{r_{12}^{3}\,r_{13}} -\frac{17}{2\,r_{12}^{3}\,r_{23}}\\
&-\frac{15\,r_{13}}{4\,r_{12}^{3}\,r_{23}^{2}} +\frac{11\,r_{13}^{2}}{2\,r_{12}^{3}\,r_{23}^{3}} -\frac{4}{r_{12}^{2}\,r_{13}\,r_{23}}\\
&-\frac{13}{4\,r_{12}^{2}\,r_{23}^{2}} +\frac{r_{13}}{r_{12}^{2}\,r_{23}^{3}} +\frac{5\,r_{13}^{2}}{4\,r_{12}^{2}\,r_{23}^{4}}\\
&+\frac{1}{2\,r_{12}\,r_{13}^{3}} -\frac{17}{2\,r_{12}\,r_{23}^{3}} +\frac{15}{r_{13}\,r_{23}^{3}}\\
&-\frac{155}{8\,r_{23}^{4}} +\frac{r_{13}^{2}}{8\,r_{23}^{6}} -\frac{r_{12}}{4\,r_{13}^{3}\,r_{23}^{2}}\\
&+\frac{161\,r_{12}}{8\,r_{13}\,r_{23}^{4}} -\frac{9\,r_{12}\,r_{13}}{8\,r_{23}^{6}} +\frac{29\,r_{12}^{2}}{8\,r_{23}^{6}}\\
&-\frac{21\,r_{12}^{3}}{8\,r_{13}\,r_{23}^{6}}\,\Big]\,\boldsymbol{n}_{12}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{2}\,m_{3}^{2}\,\Big[\,&\frac{1}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{13}^{2}}{r_{12}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{3}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{12}^{2}}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{r_{12}^{2}}{r_{13}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{1}{2\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{r_{13}^{2}}{2\,r_{12}^{2}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{1}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{13}^{2}}{r_{12}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{7}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{21}{2\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{14\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,r_{13}^{2}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{3\,r_{12}}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{3\,r_{12}}{r_{13}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{18\,r_{12}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,r_{12}^{2}}{r_{13}^{3}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{12}^{2}}{r_{13}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,r_{12}^{2}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,r_{12}^{3}}{r_{13}^{3}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{1}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{2}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})} -\frac{2\,r_{13}^{2}}{r_{12}^{2}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{4}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{30}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{4\,r_{12}}{r_{13}^{3}\,r_{23}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,r_{12}}{r_{13}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{4\,r_{12}^{3}}{r_{13}^{3}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{3\,r_{23}^{2}}{8\,r_{12}^{4}\,r_{13}^{2}} -\frac{3}{4\,r_{12}^{4}}\\
&+\frac{3\,r_{13}^{2}}{8\,r_{12}^{4}\,r_{23}^{2}} -\frac{37}{4\,r_{12}^{2}\,r_{13}^{2}} -\frac{6}{r_{12}^{2}\,r_{13}\,r_{23}}\\
&-\frac{51}{32\,r_{12}^{2}\,r_{23}^{2}} +\frac{r_{13}}{r_{12}^{2}\,r_{23}^{3}} +\frac{23\,r_{13}^{2}}{16\,r_{12}^{2}\,r_{23}^{4}}\\
&-\frac{3\,r_{13}^{4}}{32\,r_{12}^{2}\,r_{23}^{6}} -\frac{2}{r_{13}^{3}\,r_{23}} +\frac{15}{8\,r_{13}^{2}\,r_{23}^{2}}\\
&-\frac{17}{r_{13}\,r_{23}^{3}} -\frac{325}{16\,r_{23}^{4}} +\frac{47\,r_{13}^{2}}{16\,r_{23}^{6}}\\
&-\frac{4\,r_{12}}{r_{13}^{3}\,r_{23}^{2}} +\frac{3\,r_{12}}{r_{13}^{2}\,r_{23}^{3}} +\frac{35\,r_{12}}{2\,r_{13}\,r_{23}^{4}}\\
&-\frac{15\,r_{12}\,r_{13}}{4\,r_{23}^{6}} +\frac{6\,r_{12}^{2}}{r_{13}^{3}\,r_{23}^{3}} +\frac{29\,r_{12}^{2}}{32\,r_{23}^{6}}\,\Big]\,\boldsymbol{n}_{12}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{1}^{2}\,m_{3}\,\Big[\,&-\frac{57}{4\,r_{13}^{4}}\,\Big]\,\boldsymbol{n}_{13}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{1}\,m_{2}\,m_{3}\,\Big[\,&-\frac{r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{13}^{2}}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{1}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{1}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{r_{12}^{2}}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,r_{13}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{6\,r_{13}^{2}}{r_{12}^{3}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,r_{13}^{3}}{r_{12}^{3}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{10}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{11\,r_{13}}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{1}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{10}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,r_{13}}{r_{12}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{11\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,r_{12}}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{11\,r_{12}^{2}}{r_{13}^{3}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,r_{12}^{2}}{r_{13}^{2}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,r_{13}}{r_{12}^{3}\,r_{23}\,(r_{12}+r_{13}+r_{23})} -\frac{2\,r_{13}^{3}}{r_{12}^{3}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{1}{r_{12}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,r_{13}}{r_{12}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{15}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{2}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})} -\frac{2}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,r_{12}^{2}}{r_{13}^{2}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{6\,r_{23}^{3}}{r_{12}^{3}\,r_{13}^{4}} +\frac{51\,r_{23}^{2}}{16\,r_{12}^{3}\,r_{13}^{3}} +\frac{45\,r_{23}}{16\,r_{12}^{3}\,r_{13}^{2}}\\
&+\frac{13}{16\,r_{12}^{3}\,r_{13}} -\frac{1}{32\,r_{12}^{3}\,r_{23}} +\frac{63\,r_{13}^{2}}{16\,r_{12}^{3}\,r_{23}^{3}}\\
&-\frac{87\,r_{13}^{4}}{32\,r_{12}^{3}\,r_{23}^{5}} +\frac{6\,r_{23}^{2}}{r_{12}^{2}\,r_{13}^{4}} -\frac{15\,r_{23}}{4\,r_{12}^{2}\,r_{13}^{3}}\\
&-\frac{121}{8\,r_{12}^{2}\,r_{13}^{2}} +\frac{233\,r_{13}}{16\,r_{12}^{2}\,r_{23}^{3}} +\frac{45\,r_{13}^{3}}{16\,r_{12}^{2}\,r_{23}^{5}}\\
&+\frac{6\,r_{23}}{r_{12}\,r_{13}^{4}} -\frac{355}{16\,r_{12}\,r_{13}^{3}} +\frac{23}{2\,r_{12}\,r_{13}^{2}\,r_{23}}\\
&-\frac{11}{16\,r_{12}\,r_{23}^{3}} +\frac{21\,r_{13}^{2}}{8\,r_{12}\,r_{23}^{5}} -\frac{6}{r_{13}^{4}}\\
&-\frac{649}{32\,r_{13}^{3}\,r_{23}} -\frac{263}{16\,r_{13}\,r_{23}^{3}} -\frac{3\,r_{13}}{32\,r_{23}^{5}}\\
&-\frac{3\,r_{12}}{2\,r_{13}^{2}\,r_{23}^{3}} -\frac{87\,r_{12}}{32\,r_{23}^{5}} +\frac{r_{12}^{2}}{8\,r_{13}^{3}\,r_{23}^{3}}\\
&-\frac{21\,r_{12}^{2}}{8\,r_{13}\,r_{23}^{5}} +\frac{45\,r_{12}^{3}}{16\,r_{13}^{2}\,r_{23}^{5}} -\frac{3\,r_{12}^{4}}{32\,r_{13}^{3}\,r_{23}^{5}}\,\Big]\,\boldsymbol{n}_{13}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{1}\,m_{3}^{2}\,\Big[\,&-\frac{69}{2\,r_{13}^{4}}\,\Big]\,\boldsymbol{n}_{13}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{2}^{2}\,m_{3}\,\Big[\,&\frac{r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{13}^{2}}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,r_{13}}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{13}^{2}}{r_{12}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{1}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{3}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{r_{12}^{2}}{r_{13}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,r_{13}^{2}}{r_{12}^{3}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,r_{13}^{3}}{r_{12}^{3}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{3\,r_{13}}{r_{12}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{1}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{7}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{3\,r_{13}}{r_{12}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{13}^{2}}{r_{12}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{1}{2\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{21}{2\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{18\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,r_{13}^{2}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{14\,r_{12}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{r_{12}^{2}}{2\,r_{13}^{2}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,r_{12}^{2}}{r_{13}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,r_{12}^{2}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{4\,r_{13}}{r_{12}^{3}\,r_{23}\,(r_{12}+r_{13}+r_{23})} -\frac{4\,r_{13}^{3}}{r_{12}^{3}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{1}{r_{12}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{8\,r_{13}}{r_{12}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{2}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})} +\frac{30}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{2\,r_{12}^{2}}{r_{13}^{2}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{2}{r_{12}^{3}\,r_{23}} -\frac{4\,r_{13}}{r_{12}^{3}\,r_{23}^{2}}\\
&+\frac{6\,r_{13}^{2}}{r_{12}^{3}\,r_{23}^{3}} +\frac{3\,r_{23}^{2}}{8\,r_{12}^{2}\,r_{13}^{4}} -\frac{37}{4\,r_{12}^{2}\,r_{13}^{2}}\\
&+\frac{15}{8\,r_{12}^{2}\,r_{23}^{2}} +\frac{3\,r_{13}}{r_{12}^{2}\,r_{23}^{3}} -\frac{6}{r_{12}\,r_{13}^{2}\,r_{23}}\\
&-\frac{17}{r_{12}\,r_{23}^{3}} +\frac{35\,r_{13}}{2\,r_{12}\,r_{23}^{4}} -\frac{3}{4\,r_{13}^{4}}\\
&-\frac{51}{32\,r_{13}^{2}\,r_{23}^{2}} -\frac{325}{16\,r_{23}^{4}} +\frac{29\,r_{13}^{2}}{32\,r_{23}^{6}}\\
&+\frac{r_{12}}{r_{13}^{2}\,r_{23}^{3}} -\frac{15\,r_{12}\,r_{13}}{4\,r_{23}^{6}} +\frac{3\,r_{12}^{2}}{8\,r_{13}^{4}\,r_{23}^{2}}\\
&+\frac{23\,r_{12}^{2}}{16\,r_{13}^{2}\,r_{23}^{4}} +\frac{47\,r_{12}^{2}}{16\,r_{23}^{6}} -\frac{3\,r_{12}^{4}}{32\,r_{13}^{2}\,r_{23}^{6}}\,\Big]\,\boldsymbol{n}_{13}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{2}\,m_{3}^{2}\,\Big[\,&\frac{1}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{13}^{2}}{r_{12}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{3}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,r_{12}}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{12}^{2}}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{r_{12}^{2}}{r_{13}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{1}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{12}{r_{12}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{3\,r_{13}}{r_{12}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{12\,r_{13}^{2}}{r_{12}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{13}^{3}}{r_{12}\,r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{3}{2\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{15}{2\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{22\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{3\,r_{12}}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,r_{12}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,r_{12}\,r_{13}}{r_{23}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{r_{12}^{2}}{r_{13}^{3}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{9\,r_{12}^{2}}{2\,r_{13}^{2}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{12}^{2}}{r_{13}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{1}{r_{12}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{28\,r_{13}}{r_{12}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{1}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{2}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{6}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,r_{12}^{2}}{r_{13}^{2}\,r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{r_{23}^{2}}{4\,r_{12}^{3}\,r_{13}^{3}}\\
&+\frac{1}{2\,r_{12}^{3}\,r_{13}} -\frac{r_{13}}{4\,r_{12}^{3}\,r_{23}^{2}} -\frac{18}{r_{12}\,r_{13}^{3}}\\
&-\frac{4}{r_{12}\,r_{13}^{2}\,r_{23}} +\frac{15}{r_{12}\,r_{23}^{3}} +\frac{161\,r_{13}}{8\,r_{12}\,r_{23}^{4}}\\
&-\frac{21\,r_{13}^{3}}{8\,r_{12}\,r_{23}^{6}} -\frac{6}{r_{13}^{4}} -\frac{17}{2\,r_{13}^{3}\,r_{23}}\\
&-\frac{13}{4\,r_{13}^{2}\,r_{23}^{2}} -\frac{17}{2\,r_{13}\,r_{23}^{3}} -\frac{155}{8\,r_{23}^{4}}\\
&+\frac{29\,r_{13}^{2}}{8\,r_{23}^{6}} +\frac{6\,r_{12}}{r_{13}^{4}\,r_{23}} -\frac{15\,r_{12}}{4\,r_{13}^{3}\,r_{23}^{2}}\\
&+\frac{r_{12}}{r_{13}^{2}\,r_{23}^{3}} -\frac{9\,r_{12}\,r_{13}}{8\,r_{23}^{6}} +\frac{6\,r_{12}^{2}}{r_{13}^{4}\,r_{23}^{2}}\\
&+\frac{11\,r_{12}^{2}}{2\,r_{13}^{3}\,r_{23}^{3}} +\frac{5\,r_{12}^{2}}{4\,r_{13}^{2}\,r_{23}^{4}} +\frac{r_{12}^{2}}{8\,r_{23}^{6}}\\
&-\frac{6\,r_{12}^{3}}{r_{13}^{4}\,r_{23}^{3}}\,\Big]\,\boldsymbol{n}_{13}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{3}^{3}\,\Big[\,&-\frac{9}{r_{13}^{4}}\,\Big]\,\boldsymbol{n}_{13}
\end{aligned}
$$

## 天体 2

### ニュートン：$\boldsymbol a_2^{\rm N}$

$\boldsymbol a_2^{\rm N}$ は次のブロックの和：

$$
\begin{aligned}
G\,m_{3}\,\Big[\,&-\frac{1}{r_{23}^{2}}\,\Big]\,\boldsymbol{n}_{23}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{1}\,\Big[\,&-\frac{1}{r_{12}^{2}}\,\Big]\,\boldsymbol{n}_{21}
\end{aligned}
$$

### 1PN：$\boldsymbol a_2^{(1)}$

$\boldsymbol a_2^{(1)}$ は次のブロックの和：

$$
\begin{aligned}
G\,m_{3}\,\Big[\,&\frac{3\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}}{2\,r_{23}^{2}} -\frac{v_{2}^{2}}{r_{23}^{2}} +\frac{4\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{2}}\\
&-\frac{2\,v_{3}^{2}}{r_{23}^{2}}\,\Big]\,\boldsymbol{n}_{23}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{1}\,\Big[\,&\frac{3\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}}{2\,r_{12}^{2}} -\frac{v_{2}^{2}}{r_{12}^{2}} +\frac{4\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}}\\
&-\frac{2\,v_{1}^{2}}{r_{12}^{2}}\,\Big]\,\boldsymbol{n}_{21}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{3}\,\Big[\,&\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}} -\frac{3\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{2}}\,\Big]\,\boldsymbol{v}_{2}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{1}\,\Big[\,&\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{2}} -\frac{3\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}}\,\Big]\,\boldsymbol{v}_{2}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{3}\,\Big[\,&-\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}} +\frac{3\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{2}}\,\Big]\,\boldsymbol{v}_{3}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{1}\,\Big[\,&-\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{2}} +\frac{3\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}}\,\Big]\,\boldsymbol{v}_{1}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}\,m_{3}\,\Big[\,&\frac{5}{r_{23}^{3}}\,\Big]\,\boldsymbol{n}_{23}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}^{2}\,\Big[\,&\frac{4}{r_{23}^{3}}\,\Big]\,\boldsymbol{n}_{23}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}\,m_{1}\,\Big[\,&\frac{4}{r_{23}^{2}\,r_{12}} +\frac{5}{4\,r_{23}^{2}\,r_{13}} -\frac{r_{12}^{2}}{4\,r_{23}^{2}\,r_{13}^{3}}\\
&+\frac{15}{4\,r_{13}^{3}} -\frac{7\,r_{23}}{2\,r_{12}\,r_{13}^{3}}\,\Big]\,\boldsymbol{n}_{23}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}\,m_{1}\,\Big[\,&\frac{5}{r_{12}^{3}}\,\Big]\,\boldsymbol{n}_{21}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}\,m_{1}\,\Big[\,&\frac{4}{r_{23}\,r_{12}^{2}} -\frac{7\,r_{12}}{2\,r_{23}\,r_{13}^{3}} +\frac{5}{4\,r_{12}^{2}\,r_{13}}\\
&+\frac{15}{4\,r_{13}^{3}} -\frac{r_{23}^{2}}{4\,r_{12}^{2}\,r_{13}^{3}}\,\Big]\,\boldsymbol{n}_{21}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}^{2}\,\Big[\,&\frac{4}{r_{12}^{3}}\,\Big]\,\boldsymbol{n}_{21}
\end{aligned}
$$

### 2PN：$\boldsymbol a_2^{(2)}$

$\boldsymbol a_2^{(2)}$ は次のブロックの和：

$$
\begin{aligned}
G\,m_{3}\,\Big[\,&\frac{3\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,v_{2}^{2}}{2\,r_{23}^{2}} -\frac{6\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{2}} +\frac{9\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,v_{3}^{2}}{2\,r_{23}^{2}}\\
&-\frac{15\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{4}}{8\,r_{23}^{2}} +\frac{4\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,v_{3}^{2}}{r_{23}^{2}} -\frac{2\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{23}^{2}}\\
&-\frac{2\,v_{3}^{4}}{r_{23}^{2}}\,\Big]\,\boldsymbol{n}_{23}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{1}\,\Big[\,&\frac{3\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,v_{2}^{2}}{2\,r_{12}^{2}} -\frac{6\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}} +\frac{9\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,v_{1}^{2}}{2\,r_{12}^{2}}\\
&-\frac{15\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{4}}{8\,r_{12}^{2}} +\frac{4\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,v_{1}^{2}}{r_{12}^{2}} -\frac{2\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{12}^{2}}\\
&-\frac{2\,v_{1}^{4}}{r_{12}^{2}}\,\Big]\,\boldsymbol{n}_{21}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{3}\,\Big[\,&-\frac{6\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{23}^{2}} -\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{2}} +\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,v_{3}^{2}}{r_{23}^{2}}\\
&+\frac{(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,v_{2}^{2}}{r_{23}^{2}} +\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{2}} -\frac{5\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,v_{3}^{2}}{r_{23}^{2}}\\
&+\frac{9\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{3}}{2\,r_{23}^{2}}\,\Big]\,\boldsymbol{v}_{2}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{1}\,\Big[\,&-\frac{6\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{12}^{2}} -\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}} +\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,v_{1}^{2}}{r_{12}^{2}}\\
&+\frac{(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,v_{2}^{2}}{r_{12}^{2}} +\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}} -\frac{5\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,v_{1}^{2}}{r_{12}^{2}}\\
&+\frac{9\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{3}}{2\,r_{12}^{2}}\,\Big]\,\boldsymbol{v}_{2}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{3}\,\Big[\,&\frac{6\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{23}^{2}} +\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{2}} -\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,v_{3}^{2}}{r_{23}^{2}}\\
&-\frac{(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,v_{2}^{2}}{r_{23}^{2}} -\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{2}} +\frac{5\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,v_{3}^{2}}{r_{23}^{2}}\\
&-\frac{9\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{3}}{2\,r_{23}^{2}}\,\Big]\,\boldsymbol{v}_{3}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{1}\,\Big[\,&\frac{6\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{12}^{2}} +\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}} -\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,v_{1}^{2}}{r_{12}^{2}}\\
&-\frac{(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,v_{2}^{2}}{r_{12}^{2}} -\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}} +\frac{5\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,v_{1}^{2}}{r_{12}^{2}}\\
&-\frac{9\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{3}}{2\,r_{12}^{2}}\,\Big]\,\boldsymbol{v}_{1}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}\,m_{3}\,\Big[\,&-\frac{39\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{3}} +\frac{39\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})^{2}}{2\,r_{23}^{3}} +\frac{17\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}}{2\,r_{23}^{3}}\\
&-\frac{15\,v_{2}^{2}}{4\,r_{23}^{3}} -\frac{5\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{2\,r_{23}^{3}} +\frac{5\,v_{3}^{2}}{4\,r_{23}^{3}}\,\Big]\,\boldsymbol{n}_{23}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}^{2}\,\Big[\,&-\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{3}} +\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{23}^{3}} -\frac{6\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{23}^{3}}\\
&-\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{3}} +\frac{4\,v_{3}^{2}}{r_{23}^{3}}\,\Big]\,\boldsymbol{n}_{23}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}\,m_{1}\,\Big[\,&\frac{2\,v_{2}^{2}\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,v_{3}^{2}\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{1}^{2}\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{2\,v_{2}^{2}\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,v_{3}^{2}\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{1}^{2}\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}}{(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,v_{2}^{2}}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{64\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{2}^{2}\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{3}^{2}\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{1}^{2}\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{2}^{2}\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{3}^{2}\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,v_{1}^{2}\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{48\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{48\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{48\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{24\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,v_{2}^{2}\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{2\,v_{3}^{2}\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{1}^{2}\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{64\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{2\,v_{2}^{2}\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{2\,v_{3}^{2}\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{1}^{2}\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{3}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{3}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{3}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{v_{2}^{2}\,r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{v_{3}^{2}\,r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{v_{1}^{2}\,r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{v_{2}^{2}\,r_{12}^{2}}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{v_{3}^{2}\,r_{12}^{2}}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{v_{1}^{2}\,r_{12}^{2}}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{12\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{12\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{v_{2}^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{5\,v_{3}^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{3\,v_{1}^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,v_{2}^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,v_{3}^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,v_{1}^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{5\,v_{2}^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{5\,v_{3}^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{40\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{5\,v_{1}^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{12\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{6\,v_{2}^{2}\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{32\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,v_{3}^{2}\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{32\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{14\,v_{1}^{2}\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,v_{3}^{2}\,r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,v_{1}^{2}\,r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}^{2}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{24\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}^{2}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{12\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}\,r_{12}^{2}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{12\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}\,r_{12}^{2}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{12\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}\,r_{12}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}\,r_{12}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}\,r_{12}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}\,r_{12}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}\,r_{12}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}\,r_{12}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{3}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{12\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{3}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{12\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{3}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{12\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{12\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{v_{2}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})} -\frac{5\,v_{3}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{3\,v_{1}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{4\,v_{3}^{2}\,r_{23}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{4\,v_{1}^{2}\,r_{23}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{24\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}^{2}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{24\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}^{2}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{12\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}\,r_{12}^{2}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{12\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}\,r_{12}^{2}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}\,r_{12}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}\,r_{12}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}\,r_{12}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}\,r_{12}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}\,r_{12}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}\,r_{12}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{3}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{12\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{3}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{12\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{3}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{6\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{23}^{2}\,r_{12}} -\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{23}^{2}\,r_{12}}\\
&-\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{2}\,r_{12}} +\frac{8\,v_{3}^{2}}{r_{23}^{2}\,r_{12}} -\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}^{2}\,r_{12}}\\
&+\frac{4\,v_{1}^{2}}{r_{23}^{2}\,r_{12}} -\frac{21\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}}{8\,r_{23}^{2}\,r_{13}} +\frac{v_{2}^{2}}{4\,r_{23}^{2}\,r_{13}}\\
&-\frac{5\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{2}\,r_{13}} -\frac{2\,v_{3}^{2}}{r_{23}^{2}\,r_{13}} -\frac{5\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}^{2}\,r_{13}}\\
&+\frac{3\,v_{1}^{2}}{2\,r_{23}^{2}\,r_{13}} +\frac{9\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}}{8\,r_{23}^{2}\,r_{13}^{3}} -\frac{7\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}^{2}}{8\,r_{23}^{2}\,r_{13}^{3}}\\
&-\frac{v_{2}^{2}\,r_{12}^{2}}{4\,r_{23}^{2}\,r_{13}^{3}} +\frac{(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{2}\,r_{13}^{3}} -\frac{v_{3}^{2}\,r_{12}^{2}}{r_{23}^{2}\,r_{13}^{3}}\\
&+\frac{(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{23}^{2}\,r_{13}^{3}} -\frac{v_{1}^{2}\,r_{12}^{2}}{2\,r_{23}^{2}\,r_{13}^{3}} +\frac{3\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}^{4}}{8\,r_{23}^{2}\,r_{13}^{5}}\\
&+\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,r_{13}^{3}} -\frac{3\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{4\,r_{23}\,r_{13}^{3}} -\frac{13\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{4\,r_{23}\,r_{13}^{3}}\\
&-\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,r_{13}^{3}} +\frac{13\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{4\,r_{23}\,r_{13}^{3}} -\frac{3\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{4\,r_{23}\,r_{13}^{5}}\\
&+\frac{3\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{3}}{4\,r_{23}\,r_{13}^{5}} -\frac{3\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{3}}{4\,r_{23}\,r_{13}^{5}} +\frac{19\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{4\,r_{13}^{3}}\\
&-\frac{41\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}}{8\,r_{13}^{3}} -\frac{19\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}}{8\,r_{13}^{3}} -\frac{v_{2}^{2}}{4\,r_{13}^{3}}\\
&-\frac{5\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{3}} -\frac{2\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{3}} +\frac{155\,v_{3}^{2}}{16\,r_{13}^{3}}\\
&-\frac{115\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{8\,r_{13}^{3}} +\frac{131\,v_{1}^{2}}{16\,r_{13}^{3}} -\frac{3\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{4\,r_{13}^{5}}\\
&+\frac{3\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}}{4\,r_{13}^{5}} +\frac{3\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}^{2}}{8\,r_{13}^{5}} -\frac{6\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{5}}\\
&+\frac{6\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{5}} -\frac{9\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{8\,r_{13}^{5}} +\frac{57\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}}{16\,r_{13}^{5}}\\
&-\frac{129\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}^{2}}{16\,r_{13}^{5}} -\frac{3\,v_{3}^{2}\,r_{12}^{2}}{16\,r_{13}^{5}} +\frac{3\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{8\,r_{13}^{5}}\\
&-\frac{3\,v_{1}^{2}\,r_{12}^{2}}{16\,r_{13}^{5}} -\frac{15\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{4}}{8\,r_{13}^{7}} +\frac{15\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{4}}{16\,r_{13}^{7}}\\
&+\frac{15\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}^{4}}{16\,r_{13}^{7}} -\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,r_{13}^{3}} +\frac{21\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}}{4\,r_{12}\,r_{13}^{3}}\\
&+\frac{v_{2}^{2}\,r_{23}}{2\,r_{12}\,r_{13}^{3}} +\frac{6\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,r_{13}^{3}} -\frac{7\,v_{3}^{2}\,r_{23}}{r_{12}\,r_{13}^{3}}\\
&+\frac{14\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,r_{13}^{3}} -\frac{10\,v_{1}^{2}\,r_{23}}{r_{12}\,r_{13}^{3}} +\frac{6\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}\,r_{12}}{r_{13}^{5}}\\
&+\frac{75\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{8\,r_{13}^{5}} -\frac{123\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{8\,r_{13}^{5}} -\frac{6\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}\,r_{12}}{r_{13}^{5}}\\
&+\frac{15\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{8\,r_{13}^{5}} +\frac{123\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{8\,r_{13}^{5}} +\frac{6\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{5}}\\
&-\frac{6\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{5}} -\frac{33\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{2\,r_{13}^{5}} +\frac{21\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}\,r_{12}}{4\,r_{13}^{5}}\\
&+\frac{33\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}\,r_{12}}{2\,r_{13}^{5}} +\frac{45\,v_{3}^{2}\,r_{23}\,r_{12}}{8\,r_{13}^{5}} -\frac{45\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{4\,r_{13}^{5}}\\
&+\frac{45\,v_{1}^{2}\,r_{23}\,r_{12}}{8\,r_{13}^{5}} -\frac{15\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}^{3}}{8\,r_{13}^{7}} +\frac{15\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}^{3}}{8\,r_{13}^{7}}\\
&+\frac{15\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}^{3}}{8\,r_{13}^{7}} -\frac{15\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}^{3}}{8\,r_{13}^{7}} +\frac{225\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}^{3}}{4\,r_{13}^{7}}\\
&-\frac{225\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}\,r_{12}^{3}}{8\,r_{13}^{7}} -\frac{225\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}\,r_{12}^{3}}{8\,r_{13}^{7}} +\frac{117\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{8\,r_{13}^{5}}\\
&-\frac{6\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{13}^{5}} -\frac{21\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{2\,r_{13}^{5}} +\frac{33\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{2\,r_{13}^{5}}\\
&-\frac{207\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{2}}{16\,r_{13}^{5}} +\frac{6\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{13}^{5}} -\frac{33\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{2\,r_{13}^{5}}\\
&-\frac{117\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}}{16\,r_{13}^{5}} -\frac{87\,v_{3}^{2}\,r_{23}^{2}}{16\,r_{13}^{5}} +\frac{87\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{8\,r_{13}^{5}}\\
&-\frac{87\,v_{1}^{2}\,r_{23}^{2}}{16\,r_{13}^{5}} -\frac{15\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}\,r_{12}^{2}}{8\,r_{13}^{7}} +\frac{225\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}\,r_{12}^{2}}{4\,r_{13}^{7}}\\
&-\frac{225\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}\,r_{12}^{2}}{4\,r_{13}^{7}} +\frac{15\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{2}\,r_{12}^{2}}{16\,r_{13}^{7}} -\frac{225\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}\,r_{12}^{2}}{4\,r_{13}^{7}}\\
&+\frac{225\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}\,r_{12}^{2}}{4\,r_{13}^{7}} +\frac{15\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}\,r_{12}^{2}}{16\,r_{13}^{7}} -\frac{435\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}\,r_{12}^{2}}{8\,r_{13}^{7}}\\
&+\frac{435\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{2}\,r_{12}^{2}}{16\,r_{13}^{7}} +\frac{435\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}\,r_{12}^{2}}{16\,r_{13}^{7}} +\frac{21\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{3}}{4\,r_{12}\,r_{13}^{5}}\\
&+\frac{225\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}\,r_{12}}{4\,r_{13}^{7}} -\frac{435\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{3}\,r_{12}}{8\,r_{13}^{7}} +\frac{435\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}\,r_{12}}{8\,r_{13}^{7}}\\
&-\frac{225\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{3}\,r_{12}}{8\,r_{13}^{7}} +\frac{435\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{3}\,r_{12}}{8\,r_{13}^{7}} -\frac{435\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}\,r_{12}}{8\,r_{13}^{7}}\\
&-\frac{225\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{3}\,r_{12}}{8\,r_{13}^{7}} -\frac{435\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{4}}{8\,r_{13}^{7}} +\frac{435\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{4}}{16\,r_{13}^{7}}\\
&+\frac{435\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{4}}{16\,r_{13}^{7}}\,\Big]\,\boldsymbol{n}_{23}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}\,m_{1}\,\Big[\,&-\frac{39\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{3}} +\frac{39\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})^{2}}{2\,r_{12}^{3}} +\frac{17\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}}{2\,r_{12}^{3}}\\
&-\frac{15\,v_{2}^{2}}{4\,r_{12}^{3}} -\frac{5\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})}{2\,r_{12}^{3}} +\frac{5\,v_{1}^{2}}{4\,r_{12}^{3}}\,\Big]\,\boldsymbol{n}_{21}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}\,m_{1}\,\Big[\,&\frac{2\,v_{2}^{2}\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,v_{3}^{2}\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{1}^{2}\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{2\,v_{2}^{2}\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,v_{3}^{2}\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{1}^{2}\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,v_{2}^{2}}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{48\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{48\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{48\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{2}^{2}\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{3}^{2}\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{1}^{2}\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{24\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{3}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{3}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}^{3}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{2\,v_{2}^{2}\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{2\,v_{3}^{2}\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{1}^{2}\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{64\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{2}^{2}\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{3}^{2}\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{1}^{2}\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{64\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{2}^{2}\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{3}^{2}\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,v_{1}^{2}\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{2}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,v_{2}^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,v_{3}^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{4\,v_{1}^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{12\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{6\,v_{2}^{2}\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{32\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{14\,v_{3}^{2}\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{32\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,v_{1}^{2}\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{12\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{12\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{v_{2}^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{3\,v_{3}^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{5\,v_{1}^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{5\,v_{2}^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{5\,v_{3}^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{40\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{5\,v_{1}^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,v_{3}^{2}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,v_{1}^{2}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{12\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{3}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{12\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{3}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{12\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}^{3}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{v_{2}^{2}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{v_{3}^{2}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{v_{1}^{2}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}^{2}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}^{2}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}\,r_{12}^{2}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}^{2}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}\,r_{12}^{2}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}^{2}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{v_{2}^{2}\,r_{23}^{2}}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{v_{3}^{2}\,r_{23}^{2}}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{v_{1}^{2}\,r_{23}^{2}}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}\,r_{12}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}\,r_{12}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{12\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{2}\,r_{12}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{12\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}\,r_{12}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{12\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{12\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{v_{2}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})} -\frac{3\,v_{3}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{5\,v_{1}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{4\,v_{3}^{2}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{4\,v_{1}^{2}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{24\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{24\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{3}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{12\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{3}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{12\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}^{3}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}^{2}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}^{2}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}\,r_{12}^{2}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}^{2}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}\,r_{12}^{2}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}^{2}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}\,r_{12}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}\,r_{12}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{12\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{2}\,r_{12}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{12\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}\,r_{12}}{r_{13}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{23}\,r_{12}^{2}} -\frac{6\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{23}\,r_{12}^{2}}\\
&-\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,r_{12}^{2}} +\frac{4\,v_{3}^{2}}{r_{23}\,r_{12}^{2}} -\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,r_{12}^{2}}\\
&+\frac{8\,v_{1}^{2}}{r_{23}\,r_{12}^{2}} -\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,r_{13}^{3}} +\frac{21\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}}{4\,r_{23}\,r_{13}^{3}}\\
&+\frac{v_{2}^{2}\,r_{12}}{2\,r_{23}\,r_{13}^{3}} +\frac{6\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,r_{13}^{3}} -\frac{10\,v_{3}^{2}\,r_{12}}{r_{23}\,r_{13}^{3}}\\
&+\frac{14\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,r_{13}^{3}} -\frac{7\,v_{1}^{2}\,r_{12}}{r_{23}\,r_{13}^{3}} +\frac{21\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}^{3}}{4\,r_{23}\,r_{13}^{5}}\\
&-\frac{21\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}}{8\,r_{12}^{2}\,r_{13}} +\frac{v_{2}^{2}}{4\,r_{12}^{2}\,r_{13}} -\frac{5\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}\,r_{13}}\\
&+\frac{3\,v_{3}^{2}}{2\,r_{12}^{2}\,r_{13}} -\frac{5\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}\,r_{13}} -\frac{2\,v_{1}^{2}}{r_{12}^{2}\,r_{13}}\\
&+\frac{19\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{4\,r_{13}^{3}} -\frac{19\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}}{8\,r_{13}^{3}} -\frac{41\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}}{8\,r_{13}^{3}}\\
&-\frac{v_{2}^{2}}{4\,r_{13}^{3}} -\frac{2\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{3}} -\frac{5\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{3}}\\
&+\frac{131\,v_{3}^{2}}{16\,r_{13}^{3}} -\frac{115\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{8\,r_{13}^{3}} +\frac{155\,v_{1}^{2}}{16\,r_{13}^{3}}\\
&+\frac{6\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{5}} -\frac{6\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{5}} -\frac{33\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{2\,r_{13}^{5}}\\
&+\frac{33\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{2\,r_{13}^{5}} -\frac{21\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{2\,r_{13}^{5}} +\frac{117\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{8\,r_{13}^{5}}\\
&-\frac{117\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{2}}{16\,r_{13}^{5}} -\frac{207\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}^{2}}{16\,r_{13}^{5}} -\frac{87\,v_{3}^{2}\,r_{12}^{2}}{16\,r_{13}^{5}}\\
&+\frac{87\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{8\,r_{13}^{5}} -\frac{87\,v_{1}^{2}\,r_{12}^{2}}{16\,r_{13}^{5}} -\frac{435\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{4}}{8\,r_{13}^{7}}\\
&+\frac{435\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{12}^{4}}{16\,r_{13}^{7}} +\frac{435\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{12}^{4}}{16\,r_{13}^{7}} +\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,r_{13}^{3}}\\
&+\frac{13\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{4\,r_{12}\,r_{13}^{3}} -\frac{13\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{4\,r_{12}\,r_{13}^{3}} -\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,r_{13}^{3}}\\
&-\frac{3\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{4\,r_{12}\,r_{13}^{3}} -\frac{6\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{5}} +\frac{6\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{5}}\\
&-\frac{6\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{5}} +\frac{6\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{5}} -\frac{33\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{2\,r_{13}^{5}}\\
&+\frac{123\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{8\,r_{13}^{5}} -\frac{123\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{8\,r_{13}^{5}} +\frac{33\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}\,r_{12}}{2\,r_{13}^{5}}\\
&+\frac{15\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{8\,r_{13}^{5}} +\frac{75\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{8\,r_{13}^{5}} +\frac{21\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}\,r_{12}}{4\,r_{13}^{5}}\\
&+\frac{45\,v_{3}^{2}\,r_{23}\,r_{12}}{8\,r_{13}^{5}} -\frac{45\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{4\,r_{13}^{5}} +\frac{45\,v_{1}^{2}\,r_{23}\,r_{12}}{8\,r_{13}^{5}}\\
&-\frac{435\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}^{3}}{8\,r_{13}^{7}} +\frac{435\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}^{3}}{8\,r_{13}^{7}} +\frac{435\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}^{3}}{8\,r_{13}^{7}}\\
&-\frac{435\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}^{3}}{8\,r_{13}^{7}} +\frac{225\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}^{3}}{4\,r_{13}^{7}} -\frac{225\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}\,r_{12}^{3}}{8\,r_{13}^{7}}\\
&-\frac{225\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}\,r_{12}^{3}}{8\,r_{13}^{7}} -\frac{7\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{2}}{8\,r_{12}^{2}\,r_{13}^{3}} +\frac{9\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}}{8\,r_{12}^{2}\,r_{13}^{3}}\\
&-\frac{v_{2}^{2}\,r_{23}^{2}}{4\,r_{12}^{2}\,r_{13}^{3}} +\frac{(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{2}\,r_{13}^{3}} -\frac{v_{3}^{2}\,r_{23}^{2}}{2\,r_{12}^{2}\,r_{13}^{3}}\\
&+\frac{(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{2}\,r_{13}^{3}} -\frac{v_{1}^{2}\,r_{23}^{2}}{r_{12}^{2}\,r_{13}^{3}} +\frac{6\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{5}}\\
&-\frac{6\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{5}} -\frac{9\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{8\,r_{13}^{5}} -\frac{129\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{2}}{16\,r_{13}^{5}}\\
&+\frac{57\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}}{16\,r_{13}^{5}} -\frac{3\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{4\,r_{13}^{5}} +\frac{3\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{2}}{8\,r_{13}^{5}}\\
&+\frac{3\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}}{4\,r_{13}^{5}} -\frac{3\,v_{3}^{2}\,r_{23}^{2}}{16\,r_{13}^{5}} +\frac{3\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{8\,r_{13}^{5}}\\
&-\frac{3\,v_{1}^{2}\,r_{23}^{2}}{16\,r_{13}^{5}} -\frac{435\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}\,r_{12}^{2}}{8\,r_{13}^{7}} +\frac{225\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}\,r_{12}^{2}}{4\,r_{13}^{7}}\\
&-\frac{225\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}\,r_{12}^{2}}{4\,r_{13}^{7}} +\frac{435\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{2}\,r_{12}^{2}}{16\,r_{13}^{7}} -\frac{225\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}\,r_{12}^{2}}{4\,r_{13}^{7}}\\
&+\frac{225\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}\,r_{12}^{2}}{4\,r_{13}^{7}} +\frac{435\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}\,r_{12}^{2}}{16\,r_{13}^{7}} -\frac{15\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}\,r_{12}^{2}}{8\,r_{13}^{7}}\\
&+\frac{15\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{2}\,r_{12}^{2}}{16\,r_{13}^{7}} +\frac{15\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}\,r_{12}^{2}}{16\,r_{13}^{7}} -\frac{3\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{3}}{4\,r_{12}\,r_{13}^{5}}\\
&+\frac{3\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{4\,r_{12}\,r_{13}^{5}} -\frac{3\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{4\,r_{12}\,r_{13}^{5}} +\frac{225\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}\,r_{12}}{4\,r_{13}^{7}}\\
&-\frac{15\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{3}\,r_{12}}{8\,r_{13}^{7}} +\frac{15\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}\,r_{12}}{8\,r_{13}^{7}} -\frac{225\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{3}\,r_{12}}{8\,r_{13}^{7}}\\
&+\frac{15\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{3}\,r_{12}}{8\,r_{13}^{7}} -\frac{15\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}\,r_{12}}{8\,r_{13}^{7}} -\frac{225\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{3}\,r_{12}}{8\,r_{13}^{7}}\\
&+\frac{3\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{4}}{8\,r_{12}^{2}\,r_{13}^{5}} -\frac{15\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{4}}{8\,r_{13}^{7}} +\frac{15\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{4}}{16\,r_{13}^{7}}\\
&+\frac{15\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{4}}{16\,r_{13}^{7}}\,\Big]\,\boldsymbol{n}_{21}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}^{2}\,\Big[\,&-\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{3}} +\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{12}^{3}} -\frac{6\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{12}^{3}}\\
&-\frac{8\,(\boldsymbol{v}_{2}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{3}} +\frac{4\,v_{1}^{2}}{r_{12}^{3}}\,\Big]\,\boldsymbol{n}_{21}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}\,m_{3}\,\Big[\,&-\frac{63\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{4\,r_{23}^{3}} +\frac{55\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{4\,r_{23}^{3}}\,\Big]\,\boldsymbol{v}_{2}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}\,m_{1}\,\Big[\,&-\frac{63\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{4\,r_{12}^{3}} +\frac{55\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{4\,r_{12}^{3}}\,\Big]\,\boldsymbol{v}_{2}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}^{2}\,\Big[\,&-\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{3}} -\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{3}}\,\Big]\,\boldsymbol{v}_{2}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}\,m_{1}\,\Big[\,&-\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{r_{23}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{3}}{r_{23}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{12\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{12\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{3}}{r_{12}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{r_{12}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{r_{23}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{3}}{r_{23}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{3}}{r_{12}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{r_{12}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})} -\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}^{2}\,r_{12}}\\
&-\frac{3\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}\,r_{13}} +\frac{13\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{4\,r_{23}^{2}\,r_{13}} +\frac{(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{2}\,r_{13}^{3}}\\
&-\frac{9\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{4\,r_{23}^{2}\,r_{13}^{3}} -\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,r_{12}^{2}} -\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,r_{13}^{3}}\\
&+\frac{9\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{4\,r_{23}\,r_{13}^{3}} +\frac{13\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{4\,r_{23}\,r_{13}^{3}} +\frac{9\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{4\,r_{23}\,r_{13}^{5}}\\
&-\frac{9\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{3}}{4\,r_{23}\,r_{13}^{5}} -\frac{3\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{2}\,r_{13}} +\frac{13\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{4\,r_{12}^{2}\,r_{13}}\\
&+\frac{(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}^{3}} -\frac{3\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{2\,r_{13}^{3}} -\frac{7\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{4\,r_{13}^{3}}\\
&+\frac{(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}^{3}} -\frac{7\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{4\,r_{13}^{3}} -\frac{3\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{2\,r_{13}^{3}}\\
&-\frac{9\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{4\,r_{13}^{5}} +\frac{9\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{4\,r_{13}^{5}} -\frac{9\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{4\,r_{13}^{5}}\\
&+\frac{9\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{4\,r_{13}^{5}} -\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,r_{13}^{3}} +\frac{13\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{4\,r_{12}\,r_{13}^{3}}\\
&+\frac{9\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{4\,r_{12}\,r_{13}^{3}} +\frac{9\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{4\,r_{13}^{5}} -\frac{9\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{4\,r_{13}^{5}}\\
&-\frac{9\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{4\,r_{13}^{5}} +\frac{9\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{4\,r_{13}^{5}} +\frac{(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{2}\,r_{13}^{3}}\\
&-\frac{9\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{4\,r_{12}^{2}\,r_{13}^{3}} +\frac{9\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{4\,r_{13}^{5}} -\frac{9\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{4\,r_{13}^{5}}\\
&+\frac{9\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{4\,r_{13}^{5}} -\frac{9\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{4\,r_{13}^{5}} -\frac{9\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{3}}{4\,r_{12}\,r_{13}^{5}}\\
&+\frac{9\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{4\,r_{12}\,r_{13}^{5}}\,\Big]\,\boldsymbol{v}_{2}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}^{2}\,\Big[\,&-\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{3}} -\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{3}}\,\Big]\,\boldsymbol{v}_{2}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}\,m_{3}\,\Big[\,&\frac{63\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{4\,r_{23}^{3}} -\frac{55\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{4\,r_{23}^{3}}\,\Big]\,\boldsymbol{v}_{3}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}^{2}\,\Big[\,&\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{3}} +\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{3}}\,\Big]\,\boldsymbol{v}_{3}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}\,m_{1}\,\Big[\,&-\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{r_{23}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{3}}{r_{23}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{48\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{3}}{r_{12}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{r_{12}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{48\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{r_{23}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{3}}{r_{23}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{48\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{3}}{r_{12}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{r_{12}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}\,r_{12}} -\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{2}\,r_{12}}\\
&+\frac{5\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}\,r_{13}} -\frac{21\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{4\,r_{23}^{2}\,r_{13}} -\frac{(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{2}\,r_{13}^{3}}\\
&+\frac{9\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{4\,r_{23}^{2}\,r_{13}^{3}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,r_{12}^{2}} +\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,r_{12}^{2}}\\
&+\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,r_{12}^{2}} +\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,r_{13}^{3}} +\frac{55\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{4\,r_{23}\,r_{13}^{3}}\\
&-\frac{63\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{4\,r_{23}\,r_{13}^{3}} -\frac{9\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{4\,r_{23}\,r_{13}^{5}} +\frac{9\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{3}}{4\,r_{23}\,r_{13}^{5}}\\
&-\frac{3\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}^{3}} -\frac{9\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{3}} +\frac{57\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{4\,r_{13}^{3}}\\
&+\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}^{3}} -\frac{21\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{2\,r_{13}^{3}} +\frac{17\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{2\,r_{13}^{3}}\\
&+\frac{9\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{4\,r_{13}^{5}} -\frac{9\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{4\,r_{13}^{5}} -\frac{45\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{4\,r_{13}^{5}}\\
&+\frac{45\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{4\,r_{13}^{5}} +\frac{21\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{2\,r_{12}\,r_{13}^{3}} -\frac{14\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,r_{13}^{3}}\\
&+\frac{45\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{4\,r_{13}^{5}} -\frac{45\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{4\,r_{13}^{5}} +\frac{27\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{2\,r_{13}^{5}}\\
&-\frac{27\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{2\,r_{13}^{5}} -\frac{27\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{2\,r_{13}^{5}} +\frac{27\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{2\,r_{13}^{5}}\,\Big]\,\boldsymbol{v}_{3}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}\,m_{1}\,\Big[\,&\frac{63\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{4\,r_{12}^{3}} -\frac{55\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{4\,r_{12}^{3}}\,\Big]\,\boldsymbol{v}_{1}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}\,m_{1}\,\Big[\,&\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{r_{23}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{3}}{r_{23}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{48\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{3}}{r_{12}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{r_{12}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}^{2}}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{3}}{r_{23}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{3}}{r_{23}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{32\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{48\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{32\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{48\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{3}}{r_{12}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{r_{12}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}\,r_{12}} +\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{2}\,r_{12}}\\
&+\frac{4\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}^{2}\,r_{12}} +\frac{8\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,r_{12}^{2}} -\frac{4\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,r_{12}^{2}}\\
&-\frac{14\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}}{r_{23}\,r_{13}^{3}} +\frac{21\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}}{2\,r_{23}\,r_{13}^{3}} +\frac{5\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{2}\,r_{13}}\\
&-\frac{21\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{4\,r_{12}^{2}\,r_{13}} +\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}^{3}} +\frac{17\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})}{2\,r_{13}^{3}}\\
&-\frac{21\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})}{2\,r_{13}^{3}} -\frac{3\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}^{3}} +\frac{57\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})}{4\,r_{13}^{3}}\\
&-\frac{9\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{3}} +\frac{27\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{12}^{2}}{2\,r_{13}^{5}} -\frac{27\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{12}^{2}}{2\,r_{13}^{5}}\\
&+\frac{2\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,r_{13}^{3}} -\frac{63\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{4\,r_{12}\,r_{13}^{3}} +\frac{55\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{4\,r_{12}\,r_{13}^{3}}\\
&-\frac{27\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{2\,r_{13}^{5}} +\frac{27\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{2\,r_{13}^{5}} -\frac{45\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}\,r_{12}}{4\,r_{13}^{5}}\\
&+\frac{45\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}\,r_{12}}{4\,r_{13}^{5}} -\frac{(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{2}\,r_{13}^{3}} +\frac{9\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{4\,r_{12}^{2}\,r_{13}^{3}}\\
&+\frac{45\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{4\,r_{13}^{5}} -\frac{45\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{4\,r_{13}^{5}} -\frac{9\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{4\,r_{13}^{5}}\\
&+\frac{9\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{4\,r_{13}^{5}} +\frac{9\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{3}}{4\,r_{12}\,r_{13}^{5}} -\frac{9\,(\boldsymbol{n}_{23}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{4\,r_{12}\,r_{13}^{5}}\,\Big]\,\boldsymbol{v}_{1}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}^{2}\,\Big[\,&\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{3}} +\frac{2\,(\boldsymbol{n}_{21}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{3}}\,\Big]\,\boldsymbol{v}_{1}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{2}^{2}\,m_{3}\,\Big[\,&-\frac{57}{4\,r_{23}^{4}}\,\Big]\,\boldsymbol{n}_{23}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{2}\,m_{3}^{2}\,\Big[\,&-\frac{69}{2\,r_{23}^{4}}\,\Big]\,\boldsymbol{n}_{23}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{2}\,m_{3}\,m_{1}\,\Big[\,&-\frac{r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{12}^{2}}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{1}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{1}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{r_{23}^{2}}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{11\,r_{12}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{11\,r_{12}^{2}}{r_{23}^{3}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,r_{12}}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,r_{12}^{2}}{r_{23}^{2}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{1}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{10}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{10}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{11\,r_{23}}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,r_{23}}{r_{12}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{6\,r_{23}^{2}}{r_{12}^{3}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{23}^{3}}{r_{12}^{3}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{15}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{1}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})} +\frac{2}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{2\,r_{12}^{2}}{r_{23}^{2}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{2}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{2}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{2\,r_{23}}{r_{12}^{3}\,r_{13}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,r_{23}}{r_{12}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{2\,r_{23}^{3}}{r_{12}^{3}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{6\,r_{13}^{3}}{r_{23}^{4}\,r_{12}^{3}} +\frac{6\,r_{13}^{2}}{r_{23}^{4}\,r_{12}^{2}} +\frac{6\,r_{13}}{r_{23}^{4}\,r_{12}}\\
&-\frac{6}{r_{23}^{4}} +\frac{51\,r_{13}^{2}}{16\,r_{23}^{3}\,r_{12}^{3}} -\frac{15\,r_{13}}{4\,r_{23}^{3}\,r_{12}^{2}}\\
&-\frac{355}{16\,r_{23}^{3}\,r_{12}} -\frac{649}{32\,r_{23}^{3}\,r_{13}} +\frac{r_{12}^{2}}{8\,r_{23}^{3}\,r_{13}^{3}}\\
&-\frac{3\,r_{12}^{4}}{32\,r_{23}^{3}\,r_{13}^{5}} +\frac{45\,r_{13}}{16\,r_{23}^{2}\,r_{12}^{3}} -\frac{121}{8\,r_{23}^{2}\,r_{12}^{2}}\\
&+\frac{23}{2\,r_{23}^{2}\,r_{12}\,r_{13}} -\frac{3\,r_{12}}{2\,r_{23}^{2}\,r_{13}^{3}} +\frac{45\,r_{12}^{3}}{16\,r_{23}^{2}\,r_{13}^{5}}\\
&+\frac{13}{16\,r_{23}\,r_{12}^{3}} -\frac{263}{16\,r_{23}\,r_{13}^{3}} -\frac{21\,r_{12}^{2}}{8\,r_{23}\,r_{13}^{5}}\\
&-\frac{1}{32\,r_{12}^{3}\,r_{13}} -\frac{11}{16\,r_{12}\,r_{13}^{3}} -\frac{87\,r_{12}}{32\,r_{13}^{5}}\\
&+\frac{233\,r_{23}}{16\,r_{12}^{2}\,r_{13}^{3}} -\frac{3\,r_{23}}{32\,r_{13}^{5}} +\frac{63\,r_{23}^{2}}{16\,r_{12}^{3}\,r_{13}^{3}}\\
&+\frac{21\,r_{23}^{2}}{8\,r_{12}\,r_{13}^{5}} +\frac{45\,r_{23}^{3}}{16\,r_{12}^{2}\,r_{13}^{5}} -\frac{87\,r_{23}^{4}}{32\,r_{12}^{3}\,r_{13}^{5}}\,\Big]\,\boldsymbol{n}_{23}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{3}^{3}\,\Big[\,&-\frac{9}{r_{23}^{4}}\,\Big]\,\boldsymbol{n}_{23}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{3}^{2}\,m_{1}\,\Big[\,&\frac{r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{12}^{2}}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{12}^{2}}{r_{23}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{1}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{3}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{r_{23}^{2}}{r_{12}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{12}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{r_{12}^{2}}{r_{23}^{3}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{3}{2\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{3\,r_{12}}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{9\,r_{12}^{2}}{2\,r_{23}^{2}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{1}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{12}^{2}}{r_{23}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{12}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{15}{2\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{3\,r_{23}}{r_{12}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{22\,r_{23}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,r_{23}\,r_{12}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{12\,r_{23}^{2}}{r_{12}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{23}^{3}}{r_{12}\,r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{1}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{1}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})} +\frac{2}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,r_{12}^{2}}{r_{23}^{2}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{6}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{28\,r_{23}}{r_{12}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{6}{r_{23}^{4}}\\
&+\frac{6\,r_{12}}{r_{23}^{4}\,r_{13}} +\frac{6\,r_{12}^{2}}{r_{23}^{4}\,r_{13}^{2}} -\frac{6\,r_{12}^{3}}{r_{23}^{4}\,r_{13}^{3}}\\
&-\frac{r_{13}^{2}}{4\,r_{23}^{3}\,r_{12}^{3}} -\frac{18}{r_{23}^{3}\,r_{12}} -\frac{17}{2\,r_{23}^{3}\,r_{13}}\\
&-\frac{15\,r_{12}}{4\,r_{23}^{3}\,r_{13}^{2}} +\frac{11\,r_{12}^{2}}{2\,r_{23}^{3}\,r_{13}^{3}} -\frac{4}{r_{23}^{2}\,r_{12}\,r_{13}}\\
&-\frac{13}{4\,r_{23}^{2}\,r_{13}^{2}} +\frac{r_{12}}{r_{23}^{2}\,r_{13}^{3}} +\frac{5\,r_{12}^{2}}{4\,r_{23}^{2}\,r_{13}^{4}}\\
&+\frac{1}{2\,r_{23}\,r_{12}^{3}} -\frac{17}{2\,r_{23}\,r_{13}^{3}} +\frac{15}{r_{12}\,r_{13}^{3}}\\
&-\frac{155}{8\,r_{13}^{4}} +\frac{r_{12}^{2}}{8\,r_{13}^{6}} -\frac{r_{23}}{4\,r_{12}^{3}\,r_{13}^{2}}\\
&+\frac{161\,r_{23}}{8\,r_{12}\,r_{13}^{4}} -\frac{9\,r_{23}\,r_{12}}{8\,r_{13}^{6}} +\frac{29\,r_{23}^{2}}{8\,r_{13}^{6}}\\
&-\frac{21\,r_{23}^{3}}{8\,r_{12}\,r_{13}^{6}}\,\Big]\,\boldsymbol{n}_{23}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{3}\,m_{1}^{2}\,\Big[\,&\frac{1}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{12}^{2}}{r_{23}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{3}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{23}^{2}}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{r_{23}^{2}}{r_{12}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{1}{2\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{r_{12}^{2}}{2\,r_{23}^{2}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{1}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{12}^{2}}{r_{23}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{7}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{21}{2\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{14\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,r_{12}^{2}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{3\,r_{23}}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{3\,r_{23}}{r_{12}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{18\,r_{23}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,r_{23}^{2}}{r_{12}^{3}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{23}^{2}}{r_{12}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,r_{23}^{2}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,r_{23}^{3}}{r_{12}^{3}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{1}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{2}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})} -\frac{2\,r_{12}^{2}}{r_{23}^{2}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{4}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{30}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{4\,r_{23}}{r_{12}^{3}\,r_{13}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,r_{23}}{r_{12}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{4\,r_{23}^{3}}{r_{12}^{3}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{3\,r_{13}^{2}}{8\,r_{23}^{4}\,r_{12}^{2}} -\frac{3}{4\,r_{23}^{4}}\\
&+\frac{3\,r_{12}^{2}}{8\,r_{23}^{4}\,r_{13}^{2}} -\frac{37}{4\,r_{23}^{2}\,r_{12}^{2}} -\frac{6}{r_{23}^{2}\,r_{12}\,r_{13}}\\
&-\frac{51}{32\,r_{23}^{2}\,r_{13}^{2}} +\frac{r_{12}}{r_{23}^{2}\,r_{13}^{3}} +\frac{23\,r_{12}^{2}}{16\,r_{23}^{2}\,r_{13}^{4}}\\
&-\frac{3\,r_{12}^{4}}{32\,r_{23}^{2}\,r_{13}^{6}} -\frac{2}{r_{12}^{3}\,r_{13}} +\frac{15}{8\,r_{12}^{2}\,r_{13}^{2}}\\
&-\frac{17}{r_{12}\,r_{13}^{3}} -\frac{325}{16\,r_{13}^{4}} +\frac{47\,r_{12}^{2}}{16\,r_{13}^{6}}\\
&-\frac{4\,r_{23}}{r_{12}^{3}\,r_{13}^{2}} +\frac{3\,r_{23}}{r_{12}^{2}\,r_{13}^{3}} +\frac{35\,r_{23}}{2\,r_{12}\,r_{13}^{4}}\\
&-\frac{15\,r_{23}\,r_{12}}{4\,r_{13}^{6}} +\frac{6\,r_{23}^{2}}{r_{12}^{3}\,r_{13}^{3}} +\frac{29\,r_{23}^{2}}{32\,r_{13}^{6}}\,\Big]\,\boldsymbol{n}_{23}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{2}^{2}\,m_{1}\,\Big[\,&-\frac{57}{4\,r_{12}^{4}}\,\Big]\,\boldsymbol{n}_{21}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{2}\,m_{3}\,m_{1}\,\Big[\,&-\frac{r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{12}^{2}}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{1}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{1}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{r_{23}^{2}}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,r_{12}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{6\,r_{12}^{2}}{r_{23}^{3}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,r_{12}^{3}}{r_{23}^{3}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{10}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{11\,r_{12}}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{1}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{10}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,r_{12}}{r_{23}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{11\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,r_{23}}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{11\,r_{23}^{2}}{r_{12}^{3}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,r_{23}^{2}}{r_{12}^{2}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,r_{12}}{r_{23}^{3}\,r_{13}\,(r_{12}+r_{13}+r_{23})} -\frac{2\,r_{12}^{3}}{r_{23}^{3}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{1}{r_{23}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,r_{12}}{r_{23}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{15}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{2}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})} -\frac{2}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,r_{23}^{2}}{r_{12}^{2}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{6\,r_{13}^{3}}{r_{23}^{3}\,r_{12}^{4}} +\frac{51\,r_{13}^{2}}{16\,r_{23}^{3}\,r_{12}^{3}} +\frac{45\,r_{13}}{16\,r_{23}^{3}\,r_{12}^{2}}\\
&+\frac{13}{16\,r_{23}^{3}\,r_{12}} -\frac{1}{32\,r_{23}^{3}\,r_{13}} +\frac{63\,r_{12}^{2}}{16\,r_{23}^{3}\,r_{13}^{3}}\\
&-\frac{87\,r_{12}^{4}}{32\,r_{23}^{3}\,r_{13}^{5}} +\frac{6\,r_{13}^{2}}{r_{23}^{2}\,r_{12}^{4}} -\frac{15\,r_{13}}{4\,r_{23}^{2}\,r_{12}^{3}}\\
&-\frac{121}{8\,r_{23}^{2}\,r_{12}^{2}} +\frac{233\,r_{12}}{16\,r_{23}^{2}\,r_{13}^{3}} +\frac{45\,r_{12}^{3}}{16\,r_{23}^{2}\,r_{13}^{5}}\\
&+\frac{6\,r_{13}}{r_{23}\,r_{12}^{4}} -\frac{355}{16\,r_{23}\,r_{12}^{3}} +\frac{23}{2\,r_{23}\,r_{12}^{2}\,r_{13}}\\
&-\frac{11}{16\,r_{23}\,r_{13}^{3}} +\frac{21\,r_{12}^{2}}{8\,r_{23}\,r_{13}^{5}} -\frac{6}{r_{12}^{4}}\\
&-\frac{649}{32\,r_{12}^{3}\,r_{13}} -\frac{263}{16\,r_{12}\,r_{13}^{3}} -\frac{3\,r_{12}}{32\,r_{13}^{5}}\\
&-\frac{3\,r_{23}}{2\,r_{12}^{2}\,r_{13}^{3}} -\frac{87\,r_{23}}{32\,r_{13}^{5}} +\frac{r_{23}^{2}}{8\,r_{12}^{3}\,r_{13}^{3}}\\
&-\frac{21\,r_{23}^{2}}{8\,r_{12}\,r_{13}^{5}} +\frac{45\,r_{23}^{3}}{16\,r_{12}^{2}\,r_{13}^{5}} -\frac{3\,r_{23}^{4}}{32\,r_{12}^{3}\,r_{13}^{5}}\,\Big]\,\boldsymbol{n}_{21}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{2}\,m_{1}^{2}\,\Big[\,&-\frac{69}{2\,r_{12}^{4}}\,\Big]\,\boldsymbol{n}_{21}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{3}^{2}\,m_{1}\,\Big[\,&\frac{r_{12}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{12}^{2}}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,r_{12}}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{12}^{2}}{r_{23}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{1}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{3}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{r_{23}^{2}}{r_{12}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,r_{12}^{2}}{r_{23}^{3}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,r_{12}^{3}}{r_{23}^{3}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{3\,r_{12}}{r_{23}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{1}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{7}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{3\,r_{12}}{r_{23}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{12}^{2}}{r_{23}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{1}{2\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{21}{2\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{18\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,r_{12}^{2}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{14\,r_{23}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{r_{23}^{2}}{2\,r_{12}^{2}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,r_{23}^{2}}{r_{12}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,r_{23}^{2}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{4\,r_{12}}{r_{23}^{3}\,r_{13}\,(r_{12}+r_{13}+r_{23})} -\frac{4\,r_{12}^{3}}{r_{23}^{3}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{1}{r_{23}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{8\,r_{12}}{r_{23}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{2}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})} +\frac{30}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{2\,r_{23}^{2}}{r_{12}^{2}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{2}{r_{23}^{3}\,r_{13}} -\frac{4\,r_{12}}{r_{23}^{3}\,r_{13}^{2}}\\
&+\frac{6\,r_{12}^{2}}{r_{23}^{3}\,r_{13}^{3}} +\frac{3\,r_{13}^{2}}{8\,r_{23}^{2}\,r_{12}^{4}} -\frac{37}{4\,r_{23}^{2}\,r_{12}^{2}}\\
&+\frac{15}{8\,r_{23}^{2}\,r_{13}^{2}} +\frac{3\,r_{12}}{r_{23}^{2}\,r_{13}^{3}} -\frac{6}{r_{23}\,r_{12}^{2}\,r_{13}}\\
&-\frac{17}{r_{23}\,r_{13}^{3}} +\frac{35\,r_{12}}{2\,r_{23}\,r_{13}^{4}} -\frac{3}{4\,r_{12}^{4}}\\
&-\frac{51}{32\,r_{12}^{2}\,r_{13}^{2}} -\frac{325}{16\,r_{13}^{4}} +\frac{29\,r_{12}^{2}}{32\,r_{13}^{6}}\\
&+\frac{r_{23}}{r_{12}^{2}\,r_{13}^{3}} -\frac{15\,r_{23}\,r_{12}}{4\,r_{13}^{6}} +\frac{3\,r_{23}^{2}}{8\,r_{12}^{4}\,r_{13}^{2}}\\
&+\frac{23\,r_{23}^{2}}{16\,r_{12}^{2}\,r_{13}^{4}} +\frac{47\,r_{23}^{2}}{16\,r_{13}^{6}} -\frac{3\,r_{23}^{4}}{32\,r_{12}^{2}\,r_{13}^{6}}\,\Big]\,\boldsymbol{n}_{21}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{3}\,m_{1}^{2}\,\Big[\,&\frac{1}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{12}^{2}}{r_{23}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{3}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{12}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,r_{23}}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{23}^{2}}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{r_{23}^{2}}{r_{12}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{1}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{12}{r_{23}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{3\,r_{12}}{r_{23}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{12\,r_{12}^{2}}{r_{23}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{12}^{3}}{r_{23}\,r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{3}{2\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2}{r_{12}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{15}{2\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{22\,r_{12}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{3\,r_{23}}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,r_{23}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,r_{23}\,r_{12}}{r_{13}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{r_{23}^{2}}{r_{12}^{3}\,r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{9\,r_{23}^{2}}{2\,r_{12}^{2}\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{23}^{2}}{r_{12}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{1}{r_{23}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{28\,r_{12}}{r_{23}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{1}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{2}{r_{12}^{2}\,r_{13}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{6}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,r_{23}^{2}}{r_{12}^{2}\,r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{r_{13}^{2}}{4\,r_{23}^{3}\,r_{12}^{3}}\\
&+\frac{1}{2\,r_{23}^{3}\,r_{12}} -\frac{r_{12}}{4\,r_{23}^{3}\,r_{13}^{2}} -\frac{18}{r_{23}\,r_{12}^{3}}\\
&-\frac{4}{r_{23}\,r_{12}^{2}\,r_{13}} +\frac{15}{r_{23}\,r_{13}^{3}} +\frac{161\,r_{12}}{8\,r_{23}\,r_{13}^{4}}\\
&-\frac{21\,r_{12}^{3}}{8\,r_{23}\,r_{13}^{6}} -\frac{6}{r_{12}^{4}} -\frac{17}{2\,r_{12}^{3}\,r_{13}}\\
&-\frac{13}{4\,r_{12}^{2}\,r_{13}^{2}} -\frac{17}{2\,r_{12}\,r_{13}^{3}} -\frac{155}{8\,r_{13}^{4}}\\
&+\frac{29\,r_{12}^{2}}{8\,r_{13}^{6}} +\frac{6\,r_{23}}{r_{12}^{4}\,r_{13}} -\frac{15\,r_{23}}{4\,r_{12}^{3}\,r_{13}^{2}}\\
&+\frac{r_{23}}{r_{12}^{2}\,r_{13}^{3}} -\frac{9\,r_{23}\,r_{12}}{8\,r_{13}^{6}} +\frac{6\,r_{23}^{2}}{r_{12}^{4}\,r_{13}^{2}}\\
&+\frac{11\,r_{23}^{2}}{2\,r_{12}^{3}\,r_{13}^{3}} +\frac{5\,r_{23}^{2}}{4\,r_{12}^{2}\,r_{13}^{4}} +\frac{r_{23}^{2}}{8\,r_{13}^{6}}\\
&-\frac{6\,r_{23}^{3}}{r_{12}^{4}\,r_{13}^{3}}\,\Big]\,\boldsymbol{n}_{21}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{1}^{3}\,\Big[\,&-\frac{9}{r_{12}^{4}}\,\Big]\,\boldsymbol{n}_{21}
\end{aligned}
$$

## 天体 3

### ニュートン：$\boldsymbol a_3^{\rm N}$

$\boldsymbol a_3^{\rm N}$ は次のブロックの和：

$$
\begin{aligned}
G\,m_{1}\,\Big[\,&-\frac{1}{r_{13}^{2}}\,\Big]\,\boldsymbol{n}_{31}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{2}\,\Big[\,&-\frac{1}{r_{23}^{2}}\,\Big]\,\boldsymbol{n}_{32}
\end{aligned}
$$

### 1PN：$\boldsymbol a_3^{(1)}$

$\boldsymbol a_3^{(1)}$ は次のブロックの和：

$$
\begin{aligned}
G\,m_{1}\,\Big[\,&\frac{3\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}}{2\,r_{13}^{2}} -\frac{v_{3}^{2}}{r_{13}^{2}} +\frac{4\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{2}}\\
&-\frac{2\,v_{1}^{2}}{r_{13}^{2}}\,\Big]\,\boldsymbol{n}_{31}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{2}\,\Big[\,&\frac{3\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}}{2\,r_{23}^{2}} -\frac{v_{3}^{2}}{r_{23}^{2}} +\frac{4\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}}\\
&-\frac{2\,v_{2}^{2}}{r_{23}^{2}}\,\Big]\,\boldsymbol{n}_{32}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{1}\,\Big[\,&\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}} -\frac{3\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{2}}\,\Big]\,\boldsymbol{v}_{3}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{2}\,\Big[\,&\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{2}} -\frac{3\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}}\,\Big]\,\boldsymbol{v}_{3}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{1}\,\Big[\,&-\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}} +\frac{3\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{2}}\,\Big]\,\boldsymbol{v}_{1}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{2}\,\Big[\,&-\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{2}} +\frac{3\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}}\,\Big]\,\boldsymbol{v}_{2}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}\,m_{1}\,\Big[\,&\frac{5}{r_{13}^{3}}\,\Big]\,\boldsymbol{n}_{31}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}^{2}\,\Big[\,&\frac{4}{r_{13}^{3}}\,\Big]\,\boldsymbol{n}_{31}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}\,m_{2}\,\Big[\,&\frac{4}{r_{13}^{2}\,r_{23}} +\frac{5}{4\,r_{13}^{2}\,r_{12}} -\frac{r_{23}^{2}}{4\,r_{13}^{2}\,r_{12}^{3}}\\
&+\frac{15}{4\,r_{12}^{3}} -\frac{7\,r_{13}}{2\,r_{23}\,r_{12}^{3}}\,\Big]\,\boldsymbol{n}_{31}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}\,m_{2}\,\Big[\,&\frac{5}{r_{23}^{3}}\,\Big]\,\boldsymbol{n}_{32}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}\,m_{2}\,\Big[\,&\frac{4}{r_{13}\,r_{23}^{2}} -\frac{7\,r_{23}}{2\,r_{13}\,r_{12}^{3}} +\frac{5}{4\,r_{23}^{2}\,r_{12}}\\
&+\frac{15}{4\,r_{12}^{3}} -\frac{r_{13}^{2}}{4\,r_{23}^{2}\,r_{12}^{3}}\,\Big]\,\boldsymbol{n}_{32}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}^{2}\,\Big[\,&\frac{4}{r_{23}^{3}}\,\Big]\,\boldsymbol{n}_{32}
\end{aligned}
$$

### 2PN：$\boldsymbol a_3^{(2)}$

$\boldsymbol a_3^{(2)}$ は次のブロックの和：

$$
\begin{aligned}
G\,m_{1}\,\Big[\,&\frac{3\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,v_{3}^{2}}{2\,r_{13}^{2}} -\frac{6\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{2}} +\frac{9\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,v_{1}^{2}}{2\,r_{13}^{2}}\\
&-\frac{15\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{4}}{8\,r_{13}^{2}} +\frac{4\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,v_{1}^{2}}{r_{13}^{2}} -\frac{2\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{13}^{2}}\\
&-\frac{2\,v_{1}^{4}}{r_{13}^{2}}\,\Big]\,\boldsymbol{n}_{31}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{2}\,\Big[\,&\frac{3\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,v_{3}^{2}}{2\,r_{23}^{2}} -\frac{6\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}} +\frac{9\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,v_{2}^{2}}{2\,r_{23}^{2}}\\
&-\frac{15\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{4}}{8\,r_{23}^{2}} +\frac{4\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,v_{2}^{2}}{r_{23}^{2}} -\frac{2\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{23}^{2}}\\
&-\frac{2\,v_{2}^{4}}{r_{23}^{2}}\,\Big]\,\boldsymbol{n}_{32}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{1}\,\Big[\,&-\frac{6\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{13}^{2}} -\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{2}} +\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,v_{1}^{2}}{r_{13}^{2}}\\
&+\frac{(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,v_{3}^{2}}{r_{13}^{2}} +\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{2}} -\frac{5\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,v_{1}^{2}}{r_{13}^{2}}\\
&+\frac{9\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{3}}{2\,r_{13}^{2}}\,\Big]\,\boldsymbol{v}_{3}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{2}\,\Big[\,&-\frac{6\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{23}^{2}} -\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}} +\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,v_{2}^{2}}{r_{23}^{2}}\\
&+\frac{(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,v_{3}^{2}}{r_{23}^{2}} +\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}} -\frac{5\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,v_{2}^{2}}{r_{23}^{2}}\\
&+\frac{9\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{3}}{2\,r_{23}^{2}}\,\Big]\,\boldsymbol{v}_{3}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{1}\,\Big[\,&\frac{6\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{13}^{2}} +\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{2}} -\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,v_{1}^{2}}{r_{13}^{2}}\\
&-\frac{(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,v_{3}^{2}}{r_{13}^{2}} -\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{2}} +\frac{5\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,v_{1}^{2}}{r_{13}^{2}}\\
&-\frac{9\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{3}}{2\,r_{13}^{2}}\,\Big]\,\boldsymbol{v}_{1}
\end{aligned}
$$

$$
\begin{aligned}
+\;G\,m_{2}\,\Big[\,&\frac{6\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{23}^{2}} +\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}} -\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,v_{2}^{2}}{r_{23}^{2}}\\
&-\frac{(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,v_{3}^{2}}{r_{23}^{2}} -\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}} +\frac{5\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,v_{2}^{2}}{r_{23}^{2}}\\
&-\frac{9\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{3}}{2\,r_{23}^{2}}\,\Big]\,\boldsymbol{v}_{2}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}\,m_{1}\,\Big[\,&-\frac{39\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{3}} +\frac{39\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})^{2}}{2\,r_{13}^{3}} +\frac{17\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}}{2\,r_{13}^{3}}\\
&-\frac{15\,v_{3}^{2}}{4\,r_{13}^{3}} -\frac{5\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{2\,r_{13}^{3}} +\frac{5\,v_{1}^{2}}{4\,r_{13}^{3}}\,\Big]\,\boldsymbol{n}_{31}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}^{2}\,\Big[\,&-\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{3}} +\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{13}^{3}} -\frac{6\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{13}^{3}}\\
&-\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{3}} +\frac{4\,v_{1}^{2}}{r_{13}^{3}}\,\Big]\,\boldsymbol{n}_{31}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}\,m_{2}\,\Big[\,&\frac{2\,v_{3}^{2}\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,v_{1}^{2}\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{2}^{2}\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{2\,v_{3}^{2}\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,v_{1}^{2}\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{2}^{2}\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}}{(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,v_{3}^{2}}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{64\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{3}^{2}\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{1}^{2}\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{2}^{2}\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{3}^{2}\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{1}^{2}\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,v_{2}^{2}\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{48\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{48\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{48\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{24\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,v_{3}^{2}\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{2\,v_{1}^{2}\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{2}^{2}\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{64\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{2\,v_{3}^{2}\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{2\,v_{1}^{2}\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{2}^{2}\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{3}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{3}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{3}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{v_{3}^{2}\,r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{v_{1}^{2}\,r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{v_{2}^{2}\,r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{v_{3}^{2}\,r_{23}^{2}}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{v_{1}^{2}\,r_{23}^{2}}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{v_{2}^{2}\,r_{23}^{2}}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{12\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{12\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{v_{3}^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{5\,v_{1}^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{3\,v_{2}^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,v_{3}^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,v_{1}^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,v_{2}^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{5\,v_{3}^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{5\,v_{1}^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{40\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{5\,v_{2}^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{12\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{6\,v_{3}^{2}\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{32\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,v_{1}^{2}\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{32\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{14\,v_{2}^{2}\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,v_{1}^{2}\,r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,v_{2}^{2}\,r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}^{2}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{24\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}^{2}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{12\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}\,r_{23}^{2}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{12\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}\,r_{23}^{2}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{12\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}\,r_{23}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}\,r_{23}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}\,r_{23}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}\,r_{23}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}\,r_{23}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}\,r_{23}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{3}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{12\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{3}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{12\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{3}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{12\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{12\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{v_{3}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})} -\frac{5\,v_{1}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{3\,v_{2}^{2}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{4\,v_{1}^{2}\,r_{13}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{4\,v_{2}^{2}\,r_{13}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{24\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}^{2}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{24\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}^{2}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{12\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}\,r_{23}^{2}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{12\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}\,r_{23}^{2}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}\,r_{23}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}\,r_{23}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}\,r_{23}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}\,r_{23}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}\,r_{23}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}\,r_{23}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{3}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{12\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{3}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{12\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{3}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{6\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{13}^{2}\,r_{23}} -\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{13}^{2}\,r_{23}}\\
&-\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{2}\,r_{23}} +\frac{8\,v_{1}^{2}}{r_{13}^{2}\,r_{23}} -\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}^{2}\,r_{23}}\\
&+\frac{4\,v_{2}^{2}}{r_{13}^{2}\,r_{23}} -\frac{21\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}}{8\,r_{13}^{2}\,r_{12}} +\frac{v_{3}^{2}}{4\,r_{13}^{2}\,r_{12}}\\
&-\frac{5\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{2}\,r_{12}} -\frac{2\,v_{1}^{2}}{r_{13}^{2}\,r_{12}} -\frac{5\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}^{2}\,r_{12}}\\
&+\frac{3\,v_{2}^{2}}{2\,r_{13}^{2}\,r_{12}} +\frac{9\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}}{8\,r_{13}^{2}\,r_{12}^{3}} -\frac{7\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}^{2}}{8\,r_{13}^{2}\,r_{12}^{3}}\\
&-\frac{v_{3}^{2}\,r_{23}^{2}}{4\,r_{13}^{2}\,r_{12}^{3}} +\frac{(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{2}\,r_{12}^{3}} -\frac{v_{1}^{2}\,r_{23}^{2}}{r_{13}^{2}\,r_{12}^{3}}\\
&+\frac{(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{13}^{2}\,r_{12}^{3}} -\frac{v_{2}^{2}\,r_{23}^{2}}{2\,r_{13}^{2}\,r_{12}^{3}} +\frac{3\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}^{4}}{8\,r_{13}^{2}\,r_{12}^{5}}\\
&+\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,r_{12}^{3}} -\frac{3\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{4\,r_{13}\,r_{12}^{3}} -\frac{13\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{4\,r_{13}\,r_{12}^{3}}\\
&-\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,r_{12}^{3}} +\frac{13\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{4\,r_{13}\,r_{12}^{3}} -\frac{3\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{4\,r_{13}\,r_{12}^{5}}\\
&+\frac{3\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{3}}{4\,r_{13}\,r_{12}^{5}} -\frac{3\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{3}}{4\,r_{13}\,r_{12}^{5}} +\frac{19\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{4\,r_{12}^{3}}\\
&-\frac{41\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}}{8\,r_{12}^{3}} -\frac{19\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}}{8\,r_{12}^{3}} -\frac{v_{3}^{2}}{4\,r_{12}^{3}}\\
&-\frac{5\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{3}} -\frac{2\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{3}} +\frac{155\,v_{1}^{2}}{16\,r_{12}^{3}}\\
&-\frac{115\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{8\,r_{12}^{3}} +\frac{131\,v_{2}^{2}}{16\,r_{12}^{3}} -\frac{3\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{4\,r_{12}^{5}}\\
&+\frac{3\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}}{4\,r_{12}^{5}} +\frac{3\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}^{2}}{8\,r_{12}^{5}} -\frac{6\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{5}}\\
&+\frac{6\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{5}} -\frac{9\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{8\,r_{12}^{5}} +\frac{57\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}}{16\,r_{12}^{5}}\\
&-\frac{129\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}^{2}}{16\,r_{12}^{5}} -\frac{3\,v_{1}^{2}\,r_{23}^{2}}{16\,r_{12}^{5}} +\frac{3\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{8\,r_{12}^{5}}\\
&-\frac{3\,v_{2}^{2}\,r_{23}^{2}}{16\,r_{12}^{5}} -\frac{15\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{4}}{8\,r_{12}^{7}} +\frac{15\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{4}}{16\,r_{12}^{7}}\\
&+\frac{15\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}^{4}}{16\,r_{12}^{7}} -\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,r_{12}^{3}} +\frac{21\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}}{4\,r_{23}\,r_{12}^{3}}\\
&+\frac{v_{3}^{2}\,r_{13}}{2\,r_{23}\,r_{12}^{3}} +\frac{6\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,r_{12}^{3}} -\frac{7\,v_{1}^{2}\,r_{13}}{r_{23}\,r_{12}^{3}}\\
&+\frac{14\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,r_{12}^{3}} -\frac{10\,v_{2}^{2}\,r_{13}}{r_{23}\,r_{12}^{3}} +\frac{6\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}\,r_{23}}{r_{12}^{5}}\\
&+\frac{75\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{8\,r_{12}^{5}} -\frac{123\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{8\,r_{12}^{5}} -\frac{6\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}\,r_{23}}{r_{12}^{5}}\\
&+\frac{15\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{8\,r_{12}^{5}} +\frac{123\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{8\,r_{12}^{5}} +\frac{6\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{5}}\\
&-\frac{6\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{5}} -\frac{33\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{2\,r_{12}^{5}} +\frac{21\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}\,r_{23}}{4\,r_{12}^{5}}\\
&+\frac{33\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}\,r_{23}}{2\,r_{12}^{5}} +\frac{45\,v_{1}^{2}\,r_{13}\,r_{23}}{8\,r_{12}^{5}} -\frac{45\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{4\,r_{12}^{5}}\\
&+\frac{45\,v_{2}^{2}\,r_{13}\,r_{23}}{8\,r_{12}^{5}} -\frac{15\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}^{3}}{8\,r_{12}^{7}} +\frac{15\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}^{3}}{8\,r_{12}^{7}}\\
&+\frac{15\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}^{3}}{8\,r_{12}^{7}} -\frac{15\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}^{3}}{8\,r_{12}^{7}} +\frac{225\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}^{3}}{4\,r_{12}^{7}}\\
&-\frac{225\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}\,r_{23}^{3}}{8\,r_{12}^{7}} -\frac{225\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}\,r_{23}^{3}}{8\,r_{12}^{7}} +\frac{117\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{8\,r_{12}^{5}}\\
&-\frac{6\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{12}^{5}} -\frac{21\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{2\,r_{12}^{5}} +\frac{33\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{2\,r_{12}^{5}}\\
&-\frac{207\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{2}}{16\,r_{12}^{5}} +\frac{6\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{12}^{5}} -\frac{33\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{2\,r_{12}^{5}}\\
&-\frac{117\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}}{16\,r_{12}^{5}} -\frac{87\,v_{1}^{2}\,r_{13}^{2}}{16\,r_{12}^{5}} +\frac{87\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{8\,r_{12}^{5}}\\
&-\frac{87\,v_{2}^{2}\,r_{13}^{2}}{16\,r_{12}^{5}} -\frac{15\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}\,r_{23}^{2}}{8\,r_{12}^{7}} +\frac{225\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}\,r_{23}^{2}}{4\,r_{12}^{7}}\\
&-\frac{225\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}\,r_{23}^{2}}{4\,r_{12}^{7}} +\frac{15\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{2}\,r_{23}^{2}}{16\,r_{12}^{7}} -\frac{225\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}\,r_{23}^{2}}{4\,r_{12}^{7}}\\
&+\frac{225\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}\,r_{23}^{2}}{4\,r_{12}^{7}} +\frac{15\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}\,r_{23}^{2}}{16\,r_{12}^{7}} -\frac{435\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}\,r_{23}^{2}}{8\,r_{12}^{7}}\\
&+\frac{435\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{2}\,r_{23}^{2}}{16\,r_{12}^{7}} +\frac{435\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}\,r_{23}^{2}}{16\,r_{12}^{7}} +\frac{21\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{3}}{4\,r_{23}\,r_{12}^{5}}\\
&+\frac{225\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}\,r_{23}}{4\,r_{12}^{7}} -\frac{435\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{3}\,r_{23}}{8\,r_{12}^{7}} +\frac{435\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}\,r_{23}}{8\,r_{12}^{7}}\\
&-\frac{225\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{3}\,r_{23}}{8\,r_{12}^{7}} +\frac{435\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{3}\,r_{23}}{8\,r_{12}^{7}} -\frac{435\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}\,r_{23}}{8\,r_{12}^{7}}\\
&-\frac{225\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{3}\,r_{23}}{8\,r_{12}^{7}} -\frac{435\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{4}}{8\,r_{12}^{7}} +\frac{435\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{4}}{16\,r_{12}^{7}}\\
&+\frac{435\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{4}}{16\,r_{12}^{7}}\,\Big]\,\boldsymbol{n}_{31}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}\,m_{2}\,\Big[\,&-\frac{39\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{3}} +\frac{39\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})^{2}}{2\,r_{23}^{3}} +\frac{17\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}}{2\,r_{23}^{3}}\\
&-\frac{15\,v_{3}^{2}}{4\,r_{23}^{3}} -\frac{5\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})}{2\,r_{23}^{3}} +\frac{5\,v_{2}^{2}}{4\,r_{23}^{3}}\,\Big]\,\boldsymbol{n}_{32}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}\,m_{2}\,\Big[\,&\frac{2\,v_{3}^{2}\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,v_{1}^{2}\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{2}^{2}\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{2\,v_{3}^{2}\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,v_{1}^{2}\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{2}^{2}\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,v_{3}^{2}}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{48\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{48\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{48\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{3}^{2}\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{1}^{2}\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{2}^{2}\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{24\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{3}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{3}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}^{3}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{2\,v_{3}^{2}\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{2\,v_{1}^{2}\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{2}^{2}\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{64\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{3}^{2}\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{1}^{2}\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{2\,v_{2}^{2}\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{64\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{3}^{2}\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2\,v_{1}^{2}\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,v_{2}^{2}\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{2}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,v_{3}^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,v_{1}^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{4\,v_{2}^{2}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{12\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{6\,v_{3}^{2}\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{32\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{14\,v_{1}^{2}\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{32\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,v_{2}^{2}\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{12\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{12\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{v_{3}^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{3\,v_{1}^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{5\,v_{2}^{2}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{5\,v_{3}^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{5\,v_{1}^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{40\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{5\,v_{2}^{2}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,v_{1}^{2}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,v_{2}^{2}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{12\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{3}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{12\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{3}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{12\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}^{3}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{v_{3}^{2}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{v_{1}^{2}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{v_{2}^{2}\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}^{2}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}^{2}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}\,r_{23}^{2}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}^{2}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}\,r_{23}^{2}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}^{2}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{v_{3}^{2}\,r_{13}^{2}}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{v_{1}^{2}\,r_{13}^{2}}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{v_{2}^{2}\,r_{13}^{2}}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})^{2}\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}\,r_{23}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}\,r_{23}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{12\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{2}\,r_{23}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{12\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}\,r_{23}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{24\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{12\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{12\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{v_{3}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})} -\frac{3\,v_{1}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{16\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{5\,v_{2}^{2}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{4\,v_{1}^{2}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{4\,v_{2}^{2}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{24\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{24\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{3}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{12\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{3}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{12\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}^{3}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}^{2}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}^{2}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}\,r_{23}^{2}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}^{2}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}\,r_{23}^{2}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}^{2}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}\,r_{23}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}\,r_{23}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})} +\frac{12\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{2}\,r_{23}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{12\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}\,r_{23}}{r_{12}^{5}\,(r_{12}+r_{13}+r_{23})} -\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}}{r_{13}\,r_{23}^{2}} -\frac{6\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{13}\,r_{23}^{2}}\\
&-\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,r_{23}^{2}} +\frac{4\,v_{1}^{2}}{r_{13}\,r_{23}^{2}} -\frac{8\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,r_{23}^{2}}\\
&+\frac{8\,v_{2}^{2}}{r_{13}\,r_{23}^{2}} -\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,r_{12}^{3}} +\frac{21\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}}{4\,r_{13}\,r_{12}^{3}}\\
&+\frac{v_{3}^{2}\,r_{23}}{2\,r_{13}\,r_{12}^{3}} +\frac{6\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,r_{12}^{3}} -\frac{10\,v_{1}^{2}\,r_{23}}{r_{13}\,r_{12}^{3}}\\
&+\frac{14\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,r_{12}^{3}} -\frac{7\,v_{2}^{2}\,r_{23}}{r_{13}\,r_{12}^{3}} +\frac{21\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}^{3}}{4\,r_{13}\,r_{12}^{5}}\\
&-\frac{21\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}}{8\,r_{23}^{2}\,r_{12}} +\frac{v_{3}^{2}}{4\,r_{23}^{2}\,r_{12}} -\frac{5\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}\,r_{12}}\\
&+\frac{3\,v_{1}^{2}}{2\,r_{23}^{2}\,r_{12}} -\frac{5\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}\,r_{12}} -\frac{2\,v_{2}^{2}}{r_{23}^{2}\,r_{12}}\\
&+\frac{19\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{4\,r_{12}^{3}} -\frac{19\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}}{8\,r_{12}^{3}} -\frac{41\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}}{8\,r_{12}^{3}}\\
&-\frac{v_{3}^{2}}{4\,r_{12}^{3}} -\frac{2\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{3}} -\frac{5\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{3}}\\
&+\frac{131\,v_{1}^{2}}{16\,r_{12}^{3}} -\frac{115\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})}{8\,r_{12}^{3}} +\frac{155\,v_{2}^{2}}{16\,r_{12}^{3}}\\
&+\frac{6\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{5}} -\frac{6\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{5}} -\frac{33\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{2\,r_{12}^{5}}\\
&+\frac{33\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{2\,r_{12}^{5}} -\frac{21\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{2\,r_{12}^{5}} +\frac{117\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{8\,r_{12}^{5}}\\
&-\frac{117\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{2}}{16\,r_{12}^{5}} -\frac{207\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}^{2}}{16\,r_{12}^{5}} -\frac{87\,v_{1}^{2}\,r_{23}^{2}}{16\,r_{12}^{5}}\\
&+\frac{87\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{8\,r_{12}^{5}} -\frac{87\,v_{2}^{2}\,r_{23}^{2}}{16\,r_{12}^{5}} -\frac{435\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{4}}{8\,r_{12}^{7}}\\
&+\frac{435\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{23}^{4}}{16\,r_{12}^{7}} +\frac{435\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{23}^{4}}{16\,r_{12}^{7}} +\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,r_{12}^{3}}\\
&+\frac{13\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{4\,r_{23}\,r_{12}^{3}} -\frac{13\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{4\,r_{23}\,r_{12}^{3}} -\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,r_{12}^{3}}\\
&-\frac{3\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{4\,r_{23}\,r_{12}^{3}} -\frac{6\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{5}} +\frac{6\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{5}}\\
&-\frac{6\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{5}} +\frac{6\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{5}} -\frac{33\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{2\,r_{12}^{5}}\\
&+\frac{123\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{8\,r_{12}^{5}} -\frac{123\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{8\,r_{12}^{5}} +\frac{33\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}\,r_{23}}{2\,r_{12}^{5}}\\
&+\frac{15\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{8\,r_{12}^{5}} +\frac{75\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{8\,r_{12}^{5}} +\frac{21\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}\,r_{23}}{4\,r_{12}^{5}}\\
&+\frac{45\,v_{1}^{2}\,r_{13}\,r_{23}}{8\,r_{12}^{5}} -\frac{45\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{4\,r_{12}^{5}} +\frac{45\,v_{2}^{2}\,r_{13}\,r_{23}}{8\,r_{12}^{5}}\\
&-\frac{435\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}^{3}}{8\,r_{12}^{7}} +\frac{435\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}^{3}}{8\,r_{12}^{7}} +\frac{435\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}^{3}}{8\,r_{12}^{7}}\\
&-\frac{435\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}^{3}}{8\,r_{12}^{7}} +\frac{225\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}^{3}}{4\,r_{12}^{7}} -\frac{225\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}\,r_{23}^{3}}{8\,r_{12}^{7}}\\
&-\frac{225\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}\,r_{23}^{3}}{8\,r_{12}^{7}} -\frac{7\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{2}}{8\,r_{23}^{2}\,r_{12}^{3}} +\frac{9\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}}{8\,r_{23}^{2}\,r_{12}^{3}}\\
&-\frac{v_{3}^{2}\,r_{13}^{2}}{4\,r_{23}^{2}\,r_{12}^{3}} +\frac{(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{2}\,r_{12}^{3}} -\frac{v_{1}^{2}\,r_{13}^{2}}{2\,r_{23}^{2}\,r_{12}^{3}}\\
&+\frac{(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{2}\,r_{12}^{3}} -\frac{v_{2}^{2}\,r_{13}^{2}}{r_{23}^{2}\,r_{12}^{3}} +\frac{6\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{5}}\\
&-\frac{6\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{5}} -\frac{9\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{8\,r_{12}^{5}} -\frac{129\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{2}}{16\,r_{12}^{5}}\\
&+\frac{57\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}}{16\,r_{12}^{5}} -\frac{3\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{4\,r_{12}^{5}} +\frac{3\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{2}}{8\,r_{12}^{5}}\\
&+\frac{3\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}}{4\,r_{12}^{5}} -\frac{3\,v_{1}^{2}\,r_{13}^{2}}{16\,r_{12}^{5}} +\frac{3\,(\boldsymbol{v}_{1}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{8\,r_{12}^{5}}\\
&-\frac{3\,v_{2}^{2}\,r_{13}^{2}}{16\,r_{12}^{5}} -\frac{435\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}\,r_{23}^{2}}{8\,r_{12}^{7}} +\frac{225\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}\,r_{23}^{2}}{4\,r_{12}^{7}}\\
&-\frac{225\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}\,r_{23}^{2}}{4\,r_{12}^{7}} +\frac{435\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{2}\,r_{23}^{2}}{16\,r_{12}^{7}} -\frac{225\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}\,r_{23}^{2}}{4\,r_{12}^{7}}\\
&+\frac{225\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}\,r_{23}^{2}}{4\,r_{12}^{7}} +\frac{435\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}\,r_{23}^{2}}{16\,r_{12}^{7}} -\frac{15\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}\,r_{23}^{2}}{8\,r_{12}^{7}}\\
&+\frac{15\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{2}\,r_{23}^{2}}{16\,r_{12}^{7}} +\frac{15\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{2}\,r_{23}^{2}}{16\,r_{12}^{7}} -\frac{3\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{3}}{4\,r_{23}\,r_{12}^{5}}\\
&+\frac{3\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{4\,r_{23}\,r_{12}^{5}} -\frac{3\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{4\,r_{23}\,r_{12}^{5}} +\frac{225\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}\,r_{23}}{4\,r_{12}^{7}}\\
&-\frac{15\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{3}\,r_{23}}{8\,r_{12}^{7}} +\frac{15\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}\,r_{23}}{8\,r_{12}^{7}} -\frac{225\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{3}\,r_{23}}{8\,r_{12}^{7}}\\
&+\frac{15\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{3}\,r_{23}}{8\,r_{12}^{7}} -\frac{15\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}\,r_{23}}{8\,r_{12}^{7}} -\frac{225\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{3}\,r_{23}}{8\,r_{12}^{7}}\\
&+\frac{3\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{4}}{8\,r_{23}^{2}\,r_{12}^{5}} -\frac{15\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{4}}{8\,r_{12}^{7}} +\frac{15\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})^{2}\,r_{13}^{4}}{16\,r_{12}^{7}}\\
&+\frac{15\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})^{2}\,r_{13}^{4}}{16\,r_{12}^{7}}\,\Big]\,\boldsymbol{n}_{32}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}^{2}\,\Big[\,&-\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{3}} +\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})^{2}}{r_{23}^{3}} -\frac{6\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})^{2}}{r_{23}^{3}}\\
&-\frac{8\,(\boldsymbol{v}_{3}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{3}} +\frac{4\,v_{2}^{2}}{r_{23}^{3}}\,\Big]\,\boldsymbol{n}_{32}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}\,m_{1}\,\Big[\,&-\frac{63\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{4\,r_{13}^{3}} +\frac{55\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{4\,r_{13}^{3}}\,\Big]\,\boldsymbol{v}_{3}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}\,m_{2}\,\Big[\,&-\frac{63\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{4\,r_{23}^{3}} +\frac{55\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{4\,r_{23}^{3}}\,\Big]\,\boldsymbol{v}_{3}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}^{2}\,\Big[\,&-\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{3}} -\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{3}}\,\Big]\,\boldsymbol{v}_{3}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}\,m_{2}\,\Big[\,&-\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{r_{13}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{3}}{r_{13}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{12\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{12\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{3}}{r_{23}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{r_{23}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{r_{13}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{3}}{r_{13}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{3}}{r_{23}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{r_{23}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})} -\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}^{2}\,r_{23}}\\
&-\frac{3\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}\,r_{12}} +\frac{13\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{4\,r_{13}^{2}\,r_{12}} +\frac{(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{2}\,r_{12}^{3}}\\
&-\frac{9\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{4\,r_{13}^{2}\,r_{12}^{3}} -\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,r_{23}^{2}} -\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,r_{12}^{3}}\\
&+\frac{9\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{4\,r_{13}\,r_{12}^{3}} +\frac{13\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{4\,r_{13}\,r_{12}^{3}} +\frac{9\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{4\,r_{13}\,r_{12}^{5}}\\
&-\frac{9\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{3}}{4\,r_{13}\,r_{12}^{5}} -\frac{3\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{2}\,r_{12}} +\frac{13\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{4\,r_{23}^{2}\,r_{12}}\\
&+\frac{(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}^{3}} -\frac{3\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{2\,r_{12}^{3}} -\frac{7\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{4\,r_{12}^{3}}\\
&+\frac{(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}^{3}} -\frac{7\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{4\,r_{12}^{3}} -\frac{3\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{2\,r_{12}^{3}}\\
&-\frac{9\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{4\,r_{12}^{5}} +\frac{9\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{4\,r_{12}^{5}} -\frac{9\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{4\,r_{12}^{5}}\\
&+\frac{9\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{4\,r_{12}^{5}} -\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,r_{12}^{3}} +\frac{13\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{4\,r_{23}\,r_{12}^{3}}\\
&+\frac{9\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{4\,r_{23}\,r_{12}^{3}} +\frac{9\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{4\,r_{12}^{5}} -\frac{9\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{4\,r_{12}^{5}}\\
&-\frac{9\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{4\,r_{12}^{5}} +\frac{9\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{4\,r_{12}^{5}} +\frac{(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{2}\,r_{12}^{3}}\\
&-\frac{9\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{4\,r_{23}^{2}\,r_{12}^{3}} +\frac{9\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{4\,r_{12}^{5}} -\frac{9\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{4\,r_{12}^{5}}\\
&+\frac{9\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{4\,r_{12}^{5}} -\frac{9\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{4\,r_{12}^{5}} -\frac{9\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{3}}{4\,r_{23}\,r_{12}^{5}}\\
&+\frac{9\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{4\,r_{23}\,r_{12}^{5}}\,\Big]\,\boldsymbol{v}_{3}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}^{2}\,\Big[\,&-\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{3}} -\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{3}}\,\Big]\,\boldsymbol{v}_{3}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}\,m_{1}\,\Big[\,&\frac{63\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{4\,r_{13}^{3}} -\frac{55\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{4\,r_{13}^{3}}\,\Big]\,\boldsymbol{v}_{1}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}^{2}\,\Big[\,&\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{3}} +\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{3}}\,\Big]\,\boldsymbol{v}_{1}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}\,m_{2}\,\Big[\,&-\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{r_{13}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{3}}{r_{13}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{48\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{3}}{r_{23}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{r_{23}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{48\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{r_{13}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{3}}{r_{13}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{48\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{3}}{r_{23}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{r_{23}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}\,r_{23}} -\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{2}\,r_{23}}\\
&+\frac{5\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}\,r_{12}} -\frac{21\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{4\,r_{13}^{2}\,r_{12}} -\frac{(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{2}\,r_{12}^{3}}\\
&+\frac{9\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{4\,r_{13}^{2}\,r_{12}^{3}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,r_{23}^{2}} +\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,r_{23}^{2}}\\
&+\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,r_{23}^{2}} +\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,r_{12}^{3}} +\frac{55\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{4\,r_{13}\,r_{12}^{3}}\\
&-\frac{63\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{4\,r_{13}\,r_{12}^{3}} -\frac{9\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{4\,r_{13}\,r_{12}^{5}} +\frac{9\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{3}}{4\,r_{13}\,r_{12}^{5}}\\
&-\frac{3\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}^{3}} -\frac{9\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}^{3}} +\frac{57\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{4\,r_{12}^{3}}\\
&+\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}^{3}} -\frac{21\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{2\,r_{12}^{3}} +\frac{17\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{2\,r_{12}^{3}}\\
&+\frac{9\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{4\,r_{12}^{5}} -\frac{9\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{4\,r_{12}^{5}} -\frac{45\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{4\,r_{12}^{5}}\\
&+\frac{45\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{4\,r_{12}^{5}} +\frac{21\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{2\,r_{23}\,r_{12}^{3}} -\frac{14\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,r_{12}^{3}}\\
&+\frac{45\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{4\,r_{12}^{5}} -\frac{45\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{4\,r_{12}^{5}} +\frac{27\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{2\,r_{12}^{5}}\\
&-\frac{27\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{2\,r_{12}^{5}} -\frac{27\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{2\,r_{12}^{5}} +\frac{27\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{2\,r_{12}^{5}}\,\Big]\,\boldsymbol{v}_{1}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{3}\,m_{2}\,\Big[\,&\frac{63\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{4\,r_{23}^{3}} -\frac{55\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{4\,r_{23}^{3}}\,\Big]\,\boldsymbol{v}_{2}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{1}\,m_{2}\,\Big[\,&\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{r_{13}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{3}}{r_{13}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{48\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{3}}{r_{23}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{r_{23}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}^{2}}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{3}}{r_{13}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{3}}{r_{13}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{24\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{32\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{16\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{48\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{32\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{48\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{3}}{r_{23}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{r_{23}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{8\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}^{2}\,r_{23}} +\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{r_{13}^{2}\,r_{23}}\\
&+\frac{4\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}^{2}\,r_{23}} +\frac{8\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{13}\,r_{23}^{2}} -\frac{4\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{13}\,r_{23}^{2}}\\
&-\frac{14\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}}{r_{13}\,r_{12}^{3}} +\frac{21\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}}{2\,r_{13}\,r_{12}^{3}} +\frac{5\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{2}\,r_{12}}\\
&-\frac{21\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{4\,r_{23}^{2}\,r_{12}} +\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}^{3}} +\frac{17\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})}{2\,r_{12}^{3}}\\
&-\frac{21\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})}{2\,r_{12}^{3}} -\frac{3\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{12}^{3}} +\frac{57\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})}{4\,r_{12}^{3}}\\
&-\frac{9\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{12}^{3}} +\frac{27\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{23}^{2}}{2\,r_{12}^{5}} -\frac{27\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{23}^{2}}{2\,r_{12}^{5}}\\
&+\frac{2\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}}{r_{23}\,r_{12}^{3}} -\frac{63\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}}{4\,r_{23}\,r_{12}^{3}} +\frac{55\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}}{4\,r_{23}\,r_{12}^{3}}\\
&-\frac{27\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{2\,r_{12}^{5}} +\frac{27\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{2\,r_{12}^{5}} -\frac{45\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}\,r_{23}}{4\,r_{12}^{5}}\\
&+\frac{45\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}\,r_{23}}{4\,r_{12}^{5}} -\frac{(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})\,r_{13}^{2}}{r_{23}^{2}\,r_{12}^{3}} +\frac{9\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{4\,r_{23}^{2}\,r_{12}^{3}}\\
&+\frac{45\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{4\,r_{12}^{5}} -\frac{45\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{4\,r_{12}^{5}} -\frac{9\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{2}}{4\,r_{12}^{5}}\\
&+\frac{9\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{2}}{4\,r_{12}^{5}} +\frac{9\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{1})\,r_{13}^{3}}{4\,r_{23}\,r_{12}^{5}} -\frac{9\,(\boldsymbol{n}_{31}\!\cdot\!\boldsymbol{v}_{2})\,r_{13}^{3}}{4\,r_{23}\,r_{12}^{5}}\,\Big]\,\boldsymbol{v}_{2}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{2}\,m_{2}^{2}\,\Big[\,&\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{3})}{r_{23}^{3}} +\frac{2\,(\boldsymbol{n}_{32}\!\cdot\!\boldsymbol{v}_{2})}{r_{23}^{3}}\,\Big]\,\boldsymbol{v}_{2}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{3}^{2}\,m_{1}\,\Big[\,&-\frac{57}{4\,r_{13}^{4}}\,\Big]\,\boldsymbol{n}_{31}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{3}\,m_{1}^{2}\,\Big[\,&-\frac{69}{2\,r_{13}^{4}}\,\Big]\,\boldsymbol{n}_{31}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{3}\,m_{1}\,m_{2}\,\Big[\,&-\frac{r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{23}^{2}}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{1}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{1}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{r_{13}^{2}}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{11\,r_{23}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{11\,r_{23}^{2}}{r_{13}^{3}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{16\,r_{23}}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,r_{23}^{2}}{r_{13}^{2}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{1}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{10}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{10}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{11\,r_{13}}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,r_{13}}{r_{23}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{6\,r_{13}^{2}}{r_{23}^{3}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{13}^{3}}{r_{23}^{3}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{15}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{1}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})} +\frac{2}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{2\,r_{23}^{2}}{r_{13}^{2}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{2}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{2}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{2\,r_{13}}{r_{23}^{3}\,r_{12}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,r_{13}}{r_{23}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{2\,r_{13}^{3}}{r_{23}^{3}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{6\,r_{12}^{3}}{r_{13}^{4}\,r_{23}^{3}} +\frac{6\,r_{12}^{2}}{r_{13}^{4}\,r_{23}^{2}} +\frac{6\,r_{12}}{r_{13}^{4}\,r_{23}}\\
&-\frac{6}{r_{13}^{4}} +\frac{51\,r_{12}^{2}}{16\,r_{13}^{3}\,r_{23}^{3}} -\frac{15\,r_{12}}{4\,r_{13}^{3}\,r_{23}^{2}}\\
&-\frac{355}{16\,r_{13}^{3}\,r_{23}} -\frac{649}{32\,r_{13}^{3}\,r_{12}} +\frac{r_{23}^{2}}{8\,r_{13}^{3}\,r_{12}^{3}}\\
&-\frac{3\,r_{23}^{4}}{32\,r_{13}^{3}\,r_{12}^{5}} +\frac{45\,r_{12}}{16\,r_{13}^{2}\,r_{23}^{3}} -\frac{121}{8\,r_{13}^{2}\,r_{23}^{2}}\\
&+\frac{23}{2\,r_{13}^{2}\,r_{23}\,r_{12}} -\frac{3\,r_{23}}{2\,r_{13}^{2}\,r_{12}^{3}} +\frac{45\,r_{23}^{3}}{16\,r_{13}^{2}\,r_{12}^{5}}\\
&+\frac{13}{16\,r_{13}\,r_{23}^{3}} -\frac{263}{16\,r_{13}\,r_{12}^{3}} -\frac{21\,r_{23}^{2}}{8\,r_{13}\,r_{12}^{5}}\\
&-\frac{1}{32\,r_{23}^{3}\,r_{12}} -\frac{11}{16\,r_{23}\,r_{12}^{3}} -\frac{87\,r_{23}}{32\,r_{12}^{5}}\\
&+\frac{233\,r_{13}}{16\,r_{23}^{2}\,r_{12}^{3}} -\frac{3\,r_{13}}{32\,r_{12}^{5}} +\frac{63\,r_{13}^{2}}{16\,r_{23}^{3}\,r_{12}^{3}}\\
&+\frac{21\,r_{13}^{2}}{8\,r_{23}\,r_{12}^{5}} +\frac{45\,r_{13}^{3}}{16\,r_{23}^{2}\,r_{12}^{5}} -\frac{87\,r_{13}^{4}}{32\,r_{23}^{3}\,r_{12}^{5}}\,\Big]\,\boldsymbol{n}_{31}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{1}^{3}\,\Big[\,&-\frac{9}{r_{13}^{4}}\,\Big]\,\boldsymbol{n}_{31}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{1}^{2}\,m_{2}\,\Big[\,&\frac{r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{23}^{2}}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{23}^{2}}{r_{13}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{1}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{3}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{r_{13}^{2}}{r_{23}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{23}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{r_{23}^{2}}{r_{13}^{3}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{3}{2\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{3\,r_{23}}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{9\,r_{23}^{2}}{2\,r_{13}^{2}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{1}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{23}^{2}}{r_{13}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{12}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{15}{2\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{3\,r_{13}}{r_{23}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{22\,r_{13}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,r_{13}\,r_{23}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{12\,r_{13}^{2}}{r_{23}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{13}^{3}}{r_{23}\,r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{1}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{1}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})} +\frac{2}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,r_{23}^{2}}{r_{13}^{2}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{6}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{28\,r_{13}}{r_{23}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{6}{r_{13}^{4}}\\
&+\frac{6\,r_{23}}{r_{13}^{4}\,r_{12}} +\frac{6\,r_{23}^{2}}{r_{13}^{4}\,r_{12}^{2}} -\frac{6\,r_{23}^{3}}{r_{13}^{4}\,r_{12}^{3}}\\
&-\frac{r_{12}^{2}}{4\,r_{13}^{3}\,r_{23}^{3}} -\frac{18}{r_{13}^{3}\,r_{23}} -\frac{17}{2\,r_{13}^{3}\,r_{12}}\\
&-\frac{15\,r_{23}}{4\,r_{13}^{3}\,r_{12}^{2}} +\frac{11\,r_{23}^{2}}{2\,r_{13}^{3}\,r_{12}^{3}} -\frac{4}{r_{13}^{2}\,r_{23}\,r_{12}}\\
&-\frac{13}{4\,r_{13}^{2}\,r_{12}^{2}} +\frac{r_{23}}{r_{13}^{2}\,r_{12}^{3}} +\frac{5\,r_{23}^{2}}{4\,r_{13}^{2}\,r_{12}^{4}}\\
&+\frac{1}{2\,r_{13}\,r_{23}^{3}} -\frac{17}{2\,r_{13}\,r_{12}^{3}} +\frac{15}{r_{23}\,r_{12}^{3}}\\
&-\frac{155}{8\,r_{12}^{4}} +\frac{r_{23}^{2}}{8\,r_{12}^{6}} -\frac{r_{13}}{4\,r_{23}^{3}\,r_{12}^{2}}\\
&+\frac{161\,r_{13}}{8\,r_{23}\,r_{12}^{4}} -\frac{9\,r_{13}\,r_{23}}{8\,r_{12}^{6}} +\frac{29\,r_{13}^{2}}{8\,r_{12}^{6}}\\
&-\frac{21\,r_{13}^{3}}{8\,r_{23}\,r_{12}^{6}}\,\Big]\,\boldsymbol{n}_{31}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{1}\,m_{2}^{2}\,\Big[\,&\frac{1}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{23}^{2}}{r_{13}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{3}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{13}^{2}}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{r_{13}^{2}}{r_{23}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{1}{2\,r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{r_{23}^{2}}{2\,r_{13}^{2}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{1}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{23}^{2}}{r_{13}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{7}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{21}{2\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{14\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2\,r_{23}^{2}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{3\,r_{13}}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{3\,r_{13}}{r_{23}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{18\,r_{13}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,r_{13}^{2}}{r_{23}^{3}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{13}^{2}}{r_{23}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,r_{13}^{2}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,r_{13}^{3}}{r_{23}^{3}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{1}{r_{13}^{2}\,r_{23}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{2}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})} -\frac{2\,r_{23}^{2}}{r_{13}^{2}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{4}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{30}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{4\,r_{13}}{r_{23}^{3}\,r_{12}\,(r_{12}+r_{13}+r_{23})} +\frac{8\,r_{13}}{r_{23}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{4\,r_{13}^{3}}{r_{23}^{3}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{3\,r_{12}^{2}}{8\,r_{13}^{4}\,r_{23}^{2}} -\frac{3}{4\,r_{13}^{4}}\\
&+\frac{3\,r_{23}^{2}}{8\,r_{13}^{4}\,r_{12}^{2}} -\frac{37}{4\,r_{13}^{2}\,r_{23}^{2}} -\frac{6}{r_{13}^{2}\,r_{23}\,r_{12}}\\
&-\frac{51}{32\,r_{13}^{2}\,r_{12}^{2}} +\frac{r_{23}}{r_{13}^{2}\,r_{12}^{3}} +\frac{23\,r_{23}^{2}}{16\,r_{13}^{2}\,r_{12}^{4}}\\
&-\frac{3\,r_{23}^{4}}{32\,r_{13}^{2}\,r_{12}^{6}} -\frac{2}{r_{23}^{3}\,r_{12}} +\frac{15}{8\,r_{23}^{2}\,r_{12}^{2}}\\
&-\frac{17}{r_{23}\,r_{12}^{3}} -\frac{325}{16\,r_{12}^{4}} +\frac{47\,r_{23}^{2}}{16\,r_{12}^{6}}\\
&-\frac{4\,r_{13}}{r_{23}^{3}\,r_{12}^{2}} +\frac{3\,r_{13}}{r_{23}^{2}\,r_{12}^{3}} +\frac{35\,r_{13}}{2\,r_{23}\,r_{12}^{4}}\\
&-\frac{15\,r_{13}\,r_{23}}{4\,r_{12}^{6}} +\frac{6\,r_{13}^{2}}{r_{23}^{3}\,r_{12}^{3}} +\frac{29\,r_{13}^{2}}{32\,r_{12}^{6}}\,\Big]\,\boldsymbol{n}_{31}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{3}^{2}\,m_{2}\,\Big[\,&-\frac{57}{4\,r_{23}^{4}}\,\Big]\,\boldsymbol{n}_{32}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{3}\,m_{1}\,m_{2}\,\Big[\,&-\frac{r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{23}^{2}}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{1}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{1}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{2}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{r_{13}^{2}}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,r_{23}}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{6\,r_{23}^{2}}{r_{13}^{3}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,r_{23}^{3}}{r_{13}^{3}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{10}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{11\,r_{23}}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{1}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{10}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,r_{23}}{r_{13}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{11\,r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{16\,r_{13}}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{11\,r_{13}^{2}}{r_{23}^{3}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,r_{13}^{2}}{r_{23}^{2}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,r_{23}}{r_{13}^{3}\,r_{12}\,(r_{12}+r_{13}+r_{23})} -\frac{2\,r_{23}^{3}}{r_{13}^{3}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{1}{r_{13}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,r_{23}}{r_{13}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{15}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{2}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})} -\frac{2}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,r_{13}^{2}}{r_{23}^{2}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{6\,r_{12}^{3}}{r_{13}^{3}\,r_{23}^{4}} +\frac{51\,r_{12}^{2}}{16\,r_{13}^{3}\,r_{23}^{3}} +\frac{45\,r_{12}}{16\,r_{13}^{3}\,r_{23}^{2}}\\
&+\frac{13}{16\,r_{13}^{3}\,r_{23}} -\frac{1}{32\,r_{13}^{3}\,r_{12}} +\frac{63\,r_{23}^{2}}{16\,r_{13}^{3}\,r_{12}^{3}}\\
&-\frac{87\,r_{23}^{4}}{32\,r_{13}^{3}\,r_{12}^{5}} +\frac{6\,r_{12}^{2}}{r_{13}^{2}\,r_{23}^{4}} -\frac{15\,r_{12}}{4\,r_{13}^{2}\,r_{23}^{3}}\\
&-\frac{121}{8\,r_{13}^{2}\,r_{23}^{2}} +\frac{233\,r_{23}}{16\,r_{13}^{2}\,r_{12}^{3}} +\frac{45\,r_{23}^{3}}{16\,r_{13}^{2}\,r_{12}^{5}}\\
&+\frac{6\,r_{12}}{r_{13}\,r_{23}^{4}} -\frac{355}{16\,r_{13}\,r_{23}^{3}} +\frac{23}{2\,r_{13}\,r_{23}^{2}\,r_{12}}\\
&-\frac{11}{16\,r_{13}\,r_{12}^{3}} +\frac{21\,r_{23}^{2}}{8\,r_{13}\,r_{12}^{5}} -\frac{6}{r_{23}^{4}}\\
&-\frac{649}{32\,r_{23}^{3}\,r_{12}} -\frac{263}{16\,r_{23}\,r_{12}^{3}} -\frac{3\,r_{23}}{32\,r_{12}^{5}}\\
&-\frac{3\,r_{13}}{2\,r_{23}^{2}\,r_{12}^{3}} -\frac{87\,r_{13}}{32\,r_{12}^{5}} +\frac{r_{13}^{2}}{8\,r_{23}^{3}\,r_{12}^{3}}\\
&-\frac{21\,r_{13}^{2}}{8\,r_{23}\,r_{12}^{5}} +\frac{45\,r_{13}^{3}}{16\,r_{23}^{2}\,r_{12}^{5}} -\frac{3\,r_{13}^{4}}{32\,r_{23}^{3}\,r_{12}^{5}}\,\Big]\,\boldsymbol{n}_{32}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{3}\,m_{2}^{2}\,\Big[\,&-\frac{69}{2\,r_{23}^{4}}\,\Big]\,\boldsymbol{n}_{32}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{1}^{2}\,m_{2}\,\Big[\,&\frac{r_{23}}{r_{13}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{23}^{2}}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,r_{23}}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{23}^{2}}{r_{13}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{1}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{3}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{r_{13}^{2}}{r_{23}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4\,r_{23}^{2}}{r_{13}^{3}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{4\,r_{23}^{3}}{r_{13}^{3}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{3\,r_{23}}{r_{13}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{1}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{7}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{3\,r_{23}}{r_{13}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{23}^{2}}{r_{13}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{1}{2\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{2}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{21}{2\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{18\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,r_{23}^{2}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{14\,r_{13}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{r_{13}^{2}}{2\,r_{23}^{2}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{2\,r_{13}^{2}}{r_{23}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,r_{13}^{2}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{4}{r_{13}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{4\,r_{23}}{r_{13}^{3}\,r_{12}\,(r_{12}+r_{13}+r_{23})} -\frac{4\,r_{23}^{3}}{r_{13}^{3}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{1}{r_{13}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&+\frac{8\,r_{23}}{r_{13}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{2}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})} +\frac{30}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{2\,r_{13}^{2}}{r_{23}^{2}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{2}{r_{13}^{3}\,r_{12}} -\frac{4\,r_{23}}{r_{13}^{3}\,r_{12}^{2}}\\
&+\frac{6\,r_{23}^{2}}{r_{13}^{3}\,r_{12}^{3}} +\frac{3\,r_{12}^{2}}{8\,r_{13}^{2}\,r_{23}^{4}} -\frac{37}{4\,r_{13}^{2}\,r_{23}^{2}}\\
&+\frac{15}{8\,r_{13}^{2}\,r_{12}^{2}} +\frac{3\,r_{23}}{r_{13}^{2}\,r_{12}^{3}} -\frac{6}{r_{13}\,r_{23}^{2}\,r_{12}}\\
&-\frac{17}{r_{13}\,r_{12}^{3}} +\frac{35\,r_{23}}{2\,r_{13}\,r_{12}^{4}} -\frac{3}{4\,r_{23}^{4}}\\
&-\frac{51}{32\,r_{23}^{2}\,r_{12}^{2}} -\frac{325}{16\,r_{12}^{4}} +\frac{29\,r_{23}^{2}}{32\,r_{12}^{6}}\\
&+\frac{r_{13}}{r_{23}^{2}\,r_{12}^{3}} -\frac{15\,r_{13}\,r_{23}}{4\,r_{12}^{6}} +\frac{3\,r_{13}^{2}}{8\,r_{23}^{4}\,r_{12}^{2}}\\
&+\frac{23\,r_{13}^{2}}{16\,r_{23}^{2}\,r_{12}^{4}} +\frac{47\,r_{13}^{2}}{16\,r_{12}^{6}} -\frac{3\,r_{13}^{4}}{32\,r_{23}^{2}\,r_{12}^{6}}\,\Big]\,\boldsymbol{n}_{32}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{1}\,m_{2}^{2}\,\Big[\,&\frac{1}{r_{13}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{23}^{2}}{r_{13}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{4}{r_{23}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{3}{r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} -\frac{r_{23}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{13}}{r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&-\frac{2\,r_{13}}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{13}}{r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{r_{13}^{2}}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{3}}\\
&+\frac{r_{13}^{2}}{r_{23}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{3}} +\frac{1}{r_{13}\,r_{23}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{12}{r_{13}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{3\,r_{23}}{r_{13}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{12\,r_{23}^{2}}{r_{13}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{23}^{3}}{r_{13}\,r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&-\frac{3}{2\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2}{r_{23}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{15}{2\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{22\,r_{23}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{r_{13}}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{3\,r_{13}}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{4\,r_{13}}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{2\,r_{13}\,r_{23}}{r_{12}^{4}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{r_{13}^{2}}{r_{23}^{3}\,r_{12}\,(r_{12}+r_{13}+r_{23})^{2}}\\
&+\frac{9\,r_{13}^{2}}{2\,r_{23}^{2}\,r_{12}^{2}\,(r_{12}+r_{13}+r_{23})^{2}} -\frac{2\,r_{13}^{2}}{r_{23}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})^{2}} +\frac{1}{r_{13}\,r_{23}^{2}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{28\,r_{23}}{r_{13}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{1}{r_{23}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{2}{r_{23}^{2}\,r_{12}\,(r_{12}+r_{13}+r_{23})}\\
&-\frac{6}{r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} +\frac{2\,r_{13}^{2}}{r_{23}^{2}\,r_{12}^{3}\,(r_{12}+r_{13}+r_{23})} -\frac{r_{12}^{2}}{4\,r_{13}^{3}\,r_{23}^{3}}\\
&+\frac{1}{2\,r_{13}^{3}\,r_{23}} -\frac{r_{23}}{4\,r_{13}^{3}\,r_{12}^{2}} -\frac{18}{r_{13}\,r_{23}^{3}}\\
&-\frac{4}{r_{13}\,r_{23}^{2}\,r_{12}} +\frac{15}{r_{13}\,r_{12}^{3}} +\frac{161\,r_{23}}{8\,r_{13}\,r_{12}^{4}}\\
&-\frac{21\,r_{23}^{3}}{8\,r_{13}\,r_{12}^{6}} -\frac{6}{r_{23}^{4}} -\frac{17}{2\,r_{23}^{3}\,r_{12}}\\
&-\frac{13}{4\,r_{23}^{2}\,r_{12}^{2}} -\frac{17}{2\,r_{23}\,r_{12}^{3}} -\frac{155}{8\,r_{12}^{4}}\\
&+\frac{29\,r_{23}^{2}}{8\,r_{12}^{6}} +\frac{6\,r_{13}}{r_{23}^{4}\,r_{12}} -\frac{15\,r_{13}}{4\,r_{23}^{3}\,r_{12}^{2}}\\
&+\frac{r_{13}}{r_{23}^{2}\,r_{12}^{3}} -\frac{9\,r_{13}\,r_{23}}{8\,r_{12}^{6}} +\frac{6\,r_{13}^{2}}{r_{23}^{4}\,r_{12}^{2}}\\
&+\frac{11\,r_{13}^{2}}{2\,r_{23}^{3}\,r_{12}^{3}} +\frac{5\,r_{13}^{2}}{4\,r_{23}^{2}\,r_{12}^{4}} +\frac{r_{13}^{2}}{8\,r_{12}^{6}}\\
&-\frac{6\,r_{13}^{3}}{r_{23}^{4}\,r_{12}^{3}}\,\Big]\,\boldsymbol{n}_{32}
\end{aligned}
$$

$$
\begin{aligned}
+\;G^{3}\,m_{2}^{3}\,\Big[\,&-\frac{9}{r_{23}^{4}}\,\Big]\,\boldsymbol{n}_{32}
\end{aligned}
$$

