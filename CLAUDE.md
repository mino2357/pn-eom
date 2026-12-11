# pn-eom: notes for Claude

## 重い計算の実行ルール

- 1 GB 以上のメモリを使う可能性がある Python 実行は，必ず次の形式で起動する．
  `systemd-run --user --scope -p MemoryMax=10G -p MemorySwapMax=6G -- /usr/bin/time -v python <script> ...`
  実際には，これに上限つきスライスと終了状態の扱いを足した `tools/heavy.sh` を使う：
  `tools/heavy.sh -m <1本の上限> -s <swap 上限> -l <報告ファイル> [-b] [-c <CPU>] -- python <script> ...`
  （`-b` はバックグラウンド実行．終了すると報告ファイルに /usr/bin/time -v の結果と `exit status` が残る）
- 重い計算は空いているコアで動かす．起動前に各 CPU の負荷と物理コアの対応（`lscpu -e`）を確かめ，
  使われている CPU とその同じ物理コアの組を避けて，`-c` で空いている物理コアに限る．
- 実行前に，主要な配列のサイズからピークメモリを見積もる．MemoryMax の 7 割を超えそうなら，実行前に削減策を検討する．
- Exit code 137 が出たら OOM とみなす．同じ条件で再実行せず，原因を調べてから対処する．
- 実行後は `/usr/bin/time -v` の Maximum resident set size を記録し，見積もりと比較する．

## OOM を防ぐ仕組み（2026-12-05 に用意）

- `~/.config/systemd/user/heavy.slice`：重い計算をまとめて入れるユーザー単位のスライス．
  全ジョブの合計に上限（MemoryMax，MemorySwapMax）がかかる．超えるとカーネルがスライスの中のジョブだけを止め，
  VM 全体の OOM（systemd の OOMPolicy=stop で全セッションが停止する）にはならない．
  - 上限は VM の総メモリから約 4 GB を引いた値にする．現在（2026-12-05 以降，VM 14 GB / swap 16 GB，OOMPolicy=continue）は MemoryMax=10G / MemorySwapMax=6G．
    （VM 11 GiB の間は 7G / 2G だった）．
  - MemoryHigh は付けない（infinity）．swap を禁じたジョブに MemoryHigh をかけると，止まらずに D 状態で固まり，
    メモリを抱えたまま残る（2026-12-05 のテストで確認）．
- `tools/heavy.sh`：ジョブをこのスライスに入れて起動するラッパー．1 本ごとの上限もかける（`-p OOMPolicy=continue`
  で，強制終了されたジョブの終了状態 137 がそのまま返る）．
- 確認済みの動作：1 本が自分の上限を超えると 137 で止まる．2 本の合計がスライスの上限を超えると 1 本だけが 137 で止まり，
  もう 1 本と Claude のセッションは生き残る．
- 複数の重い計算を同時に動かすときは，1 本ごとの上限の合計がスライスの上限以下になるように決める．

## 2026-12-05 の障害

- `sims/three_body/ftle_adaptive.py` の再開処理と段階の判定が，4K 格子（2161×3841 点 × 40 標本）で
  float64 の一時配列（4 隅の値の stack，nanmax/nanmin のコピー，補間の積）を大量に作り，anon-rss 9.3 GiB で
  VM 全体が OOM になった．判定は 20 万点ずつの float32 処理に，再開時の読み込みは memmap のブロック読みに直した
  （判定結果は元の処理と同じ，補間値の差は 4.8e-7）．
- FTLE の結果ファイル（`run/**/*.bin`）は 10 GB を超えることがある．`np.fromfile` で丸ごと読まず，`np.memmap` を使って
  ブロックごとに処理する．

## 停止中の計算（2026-12-05 にユーザーの指示で停止）

- 4K の FTLE（ニュートン，1PN c = 10000）：`run/zoom4k/RESUME.md` に状態と再開の手順がある（`run/` は git の対象外）．
  再開は「計算再開」と言われてから．再開前に空いているコアを確かめる．
- ニュートン・1PN・2PN の 3 枚並べ（64 点おき）：2PN が 2,074 点中 584 点で一時停止中（2026-12-10）．`run/three64/RESUME.md` に再開の手順がある．
- c = 1 の 4K 地図（1PN，t ≤ 20）：全点の段の 29% で停止中（2026-12-11）．`run/c1_4k/RESUME.md` に再開の手順がある．
- c を変える動画（16 点おき）：121 コマ中 8 コマで停止中（`run/csweep16`．再開は `sims/three_body/maps_csweep.sh` の冒頭の例）．
- 成果のまとめは `docs/summary.md`．
