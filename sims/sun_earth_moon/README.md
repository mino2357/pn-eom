# 太陽・地球・月：Newton と 1PN（光速 c' = c/k）

- 運動方程式：1PN は EIH 方程式（`docs/2pn_derivation.md` 式 (6.3) = Portegies Zwart et al. 2022 式 (4)）．
- 初期条件：J2000 の地球–月重心の平均軌道要素（Standish）と月の平均軌道要素（Meeus）から作った状態ベクトル（黄道座標，重心系）．Newton と 1PN で同一．
- 積分：DOP853，rtol = 1e-13，10 年，0.05 日ごとに出力．k = 1, 10, 100, 1000, 10⁴, 10⁵．
- 実行：`python3 simulate.py results.npz && python3 analyze.py results.npz fig`（約 3 分）．

結果の要約は `fig/summary.md`．

## 月の de Sitter 歳差（`desitter.py`，`plot_desitter.py`）

100 年積分（k = 1, 10, 100, 1000）．(i) 同じ初期座標のまま比較，(ii) Newton 側の地球–月重心の日心速度を 1+β 倍，月の地心速度を 1+α 倍して，
平均運動（地球と月の黄経の直線回帰の傾き）を 1PN 側と相対 1e-11 まで揃えて比較．
実行：`python3 desitter.py ds.npz && python3 plot_desitter.py ds.npz fig`（約 5 分，4 コア）．結果は `fig/summary_desitter.md`．
