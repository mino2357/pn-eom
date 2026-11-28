#!/bin/sh
# All runs behind docs/pyth_long.md (double-double, GBS).  About 20 minutes on 8 cores; output in run/ (not tracked).
#   cargo build --release && sh sims/three_body/run_pyth_long.sh && gnuplot sims/three_body/plot_pyth_long.gp
RUN=${1:-run}
P=./target/release/pyth
mkdir -p $RUN
$P --model N --type dd --tol 1e-26 --tend 100 --out $RUN/N > $RUN/N.log
for c in 3000 10000; do
  for m in 1pn 2pn 3pn-pair 2pn-pair; do
    $P --model $m --c $c --type dd --tol 1e-24 --tend 100 --out $RUN/c${c}_${m} > $RUN/c${c}_${m}.log &
  done
  # the same 2PN run with a looser tolerance: the difference estimates the numerical error
  $P --model 2pn --c $c --type dd --tol 1e-21 --tend 100 --out $RUN/c${c}_2pn_tol21 > $RUN/c${c}_2pn_tol21.log &
done
wait
grep -h -v "final state" $RUN/N.log $RUN/c*.log
