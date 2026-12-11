#!/bin/sh
# Scan in the speed of light: one fixed initial condition (Pythagorean problem by default), the 1PN equations taken
# as a mathematical model (no validity stop), integrated for a list of values of c; the state at t = DT, 2 DT, ...
# is written for each c, together with the Newtonian run (c = inf).  Plots: cscan_plot.py.
#   sh sims/three_body/cscan.sh OUTDIR JOBS [NPER (points per decade, 200)] [LOG10 CMIN (1)] [LOG10 CMAX (6)] [TEND (40)] [DT (5)]
# Environment: Y0 (initial positions, default the Pythagorean problem), TYPE [dd], TOL [1e-20], MAXWALL [120].
# Output: OUTDIR/newton.txt and OUTDIR/scan.txt, lines `c t x1 y1 z1 x2 .. z3 vx1 .. vz3` (bodies: masses 3, 4, 5).
OUT=$1; J=$2; NPER=${3:-200}; L0=${4:-1}; L1=${5:-6}; TEND=${6:-40}; DT=${7:-5}
Y0=${Y0:-1,3,0,-2,-1,0,1,-1,0}; TYPE=${TYPE:-dd}; TOL=${TOL:-1e-20}; MW=${MAXWALL:-120}
mkdir -p $OUT/part
COMMON="--type $TYPE --tol $TOL --tend $TEND --dt-out $DT --dump 1 --y0 $Y0 --max-wall $MW"
./target/release/pyth_lc $COMMON | awk '/dump:/{$1="inf"; print}' > $OUT/newton.txt
awk -v n=$NPER -v a=$L0 -v b=$L1 'BEGIN{for(k=0;k<=(b-a)*n;k++) printf "%d %.9g\n", k, 10^(a + k/n)}' > $OUT/clist.txt
export COMMON OUT
xargs -P $J -L 1 sh -c '[ -s $OUT/part/$0 ] || { ./target/release/pyth_lc $COMMON --c $1 --pn-limit 1e30 | awk -v c=$1 "/dump:/{\$1=c; print}" > $OUT/part/$0.tmp; mv $OUT/part/$0.tmp $OUT/part/$0; }' < $OUT/clist.txt
awk '{print $1}' $OUT/clist.txt | while read k; do cat $OUT/part/$k; done > $OUT/scan.txt
wc -l $OUT/scan.txt
