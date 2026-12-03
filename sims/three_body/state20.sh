#!/bin/sh
# States at t = T (default 20) on a grid of initial positions of mass 3 (Newton, Levi-Civita regularized pyth_lc, f64),
# with two extra runs shifted by D in x3 and in y3 for finite-difference sensitivities (FTLE).
#   sh sims/three_body/state20.sh OUT X0 X1 NX Y0 Y1 NY [JOBS (2)] [T (20)] [D (1e-5)]
# OUT.log rows: i j x y  state(18)  state shifted in x (18)  state shifted in y (18)   (state: 9 positions, 9 velocities)
OUT=$1; X0=$2; X1=$3; NX=$4; Y0=$5; Y1=$6; NY=$7; P=${8:-2}; T=${9:-20}; D=${10:-1e-5}
touch $OUT.log
cat > $OUT.one.sh <<'EOS'
#!/bin/sh
ulimit -v 1000000
LOG=$1; T=$2; D=$3; i=$4; j=$5; x=$6; y=$7
run() { timeout 300 ./target/release/pyth_lc --type f64 --tol 1e-13 --tend $T --y0 $1,$2,0,-2,-1,0,1,-1,0 2>/dev/null | awk '/final state:/ {$1=""; $2=""; print}'; }
xs=$(awk -v x=$x -v d=$D 'BEGIN{printf "%.15f", x+d}'); ys=$(awk -v y=$y -v d=$D 'BEGIN{printf "%.15f", y+d}')
a=$(run $x $y); b=$(run $xs $y); c=$(run $x $ys)
echo "$i $j $x $y $a $b $c" >> $LOG
EOS
awk -v x0=$X0 -v x1=$X1 -v nx=$NX -v y0=$Y0 -v y1=$Y1 -v ny=$NY 'FNR==NR {done[$1" "$2]=1; next} END{
  for (i=0;i<=nx;i++) for (j=0;j<=ny;j++) if (!((i" "j) in done))
    printf "%d %d %.12f %.12f\n", i, j, x0+(x1-x0)*i/nx, y0+(y1-y0)*j/ny}' $OUT.log /dev/null |
xargs -P $P -L 1 sh $OUT.one.sh $OUT.log $T $D
echo STATE_DONE
