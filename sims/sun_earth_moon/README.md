# 太陽・地球・月：Newton と 1PN（光速 c' = c/k）

- 運動方程式：1PN は EIH 方程式（`docs/2pn_derivation.md` 式 (6.3) = Portegies Zwart et al. 2022 式 (4)）．
- 初期条件：J2000 の地球–月重心の平均軌道要素（Standish）と月の平均軌道要素（Meeus）から作った状態ベクトル（黄道座標，重心系）．Newton と 1PN で同一．
- 積分：DOP853，rtol = 1e-13，10 年，0.05 日ごとに出力．k = 1, 10, 100, 1000, 10⁴, 10⁵．
- 実行：`python3 simulate.py results.npz && python3 analyze.py results.npz fig`（約 3 分）．

結果の要約は `fig/summary.md`．
