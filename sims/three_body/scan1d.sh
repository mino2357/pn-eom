#!/bin/sh
# One-dimensional scan of the initial y coordinate of mass 3 (x_3 fixed) for any model, with early escape detection.
#   sh sims/three_body/scan1d.sh OUT MODEL C TEND TOL X3 "list of y3 values"
#   MODEL: N | 1pn | 2pn (C ignored for N).  Runs in parallel on $JOBS threads (default 8); points already computed are skipped.
# OUT (sorted by y3):  y3  escaper(3,4,5; 0 none by TEND; -1 failed)  v_inf  direction  t_detect  vmax  max|dE/E|  stop
#   stop = 1 if the run was stopped because a speed reached c
OUT=$1; MODEL=$2; C=$3; T=$4; TOL=$5; X3=$6; LIST=$7
TMP=$OUT.parts; mkdir -p $TMP
cat > $TMP/one.sh <<'EOS'
#!/bin/sh
TMP=$1; MODEL=$2; C=$3; T=$4; TOL=$5; X3=$6; y=$7
[ -s $TMP/p_$y ] && exit 0
CC=""; [ $MODEL != N ] && CC="--c $C"
./target/release/pyth --model $MODEL $CC --type dd --tol $TOL --tend $T --dt-out $T --y0 $X3,$y,0,-2,-1,0,1,-1,0 --escape-stop 1 2>/dev/null | awk -v y=$y '
  /largest speed/ {v=$3} /max \|E/ {e=$6} /STOPPED: a speed reached c/ {sc=1}
  /outcome: escape/ {es=$6; vi=$8; dir=$10; td=$NF; ok=1}
  /outcome: none/ {es=0; vi=0; dir=0; td=0; ok=1}
  END { if (!ok) {es=-1} printf "%s %d %s %s %s %s %s %d\n", y, es, vi+0, dir+0, td+0, v+0, e+0, sc+0 }' > $TMP/q_$y
mv $TMP/q_$y $TMP/p_$y
EOS
echo $LIST | tr ' ' '\n' | grep . | xargs -P ${JOBS:-8} -I{} sh $TMP/one.sh $TMP $MODEL $C $T $TOL $X3 {}
cat $TMP/p_* | sort -g > $OUT
