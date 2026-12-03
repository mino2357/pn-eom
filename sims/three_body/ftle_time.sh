#!/bin/sh
# Finite-time Lyapunov exponent as a function of time on a grid of initial positions of mass 3 (Newton, Levi-Civita
# regularized pyth_lc, f64, tol 1e-13): for t = DT, 2 DT, ..., T,
#   FTLE(t) = ln(largest singular value of d(planar state at t) / d(x3, y3)) / t,
# with the derivative from two extra runs shifted by D in x3 and y3.
#   sh sims/three_body/ftle_time.sh OUT X0 X1 NX Y0 Y1 NY [JOBS (2)] [T (20)] [DT (0.1)] [D (1e-5)]
# OUT.log rows: i j x y FTLE(DT) FTLE(2 DT) ... FTLE(T)
OUT=$1; X0=$2; X1=$3; NX=$4; Y0=$5; Y1=$6; NY=$7; P=${8:-2}; T=${9:-20}; DT=${10:-0.1}; D=${11:-1e-5}
touch $OUT.log
cat > $OUT.one.sh <<'EOS'
#!/bin/sh
ulimit -v 1000000
LOG=$1; T=$2; DT=$3; D=$4; i=$5; j=$6; x=$7; y=$8
tmp=$(mktemp -d)
run() { timeout 300 ./target/release/pyth_lc --type f64 --tol 1e-13 --tend $T --dt-out $DT --dump 1 --y0 $1,$2,0,-2,-1,0,1,-1,0 2>/dev/null | awk '/dump:/ {$1=""; print}' > $3; }
xs=$(awk -v x=$x -v d=$D 'BEGIN{printf "%.15f", x+d}'); ys=$(awk -v y=$y -v d=$D 'BEGIN{printf "%.15f", y+d}')
run $x $y $tmp/a; run $xs $y $tmp/b; run $x $ys $tmp/c
r=$(paste -d' ' $tmp/a $tmp/b $tmp/c | awk -v D=$D '
  # each line: t s(18)  t s(18)  t s(18); planar components 0,1,3,4,6,7,9,10,12,13,15,16
  { a = 0; b = 0; c = 0
    for (q = 0; q < 18; q++) { if (q % 3 == 2) continue
      u = ($(21 + q) - $(2 + q)) / D; w = ($(40 + q) - $(2 + q)) / D
      a += u * u; b += u * w; c += w * w }
    s2 = (a + c) / 2 + sqrt(((a - c) / 2) ^ 2 + b * b)
    printf " %.5f", (NF == 57 && s2 > 0) ? log(s2) / (2 * $1) : -9 }')
rm -rf $tmp
echo "$i $j $x $y$r" >> $LOG
EOS
awk -v x0=$X0 -v x1=$X1 -v nx=$NX -v y0=$Y0 -v y1=$Y1 -v ny=$NY 'FNR==NR {done[$1" "$2]=1; next} END{
  for (i=0;i<=nx;i++) for (j=0;j<=ny;j++) if (!((i" "j) in done))
    printf "%d %d %.12f %.12f\n", i, j, x0+(x1-x0)*i/nx, y0+(y1-y0)*j/ny}' $OUT.log /dev/null |
xargs -P $P -L 1 sh $OUT.one.sh $OUT.log $T $DT $D
echo FTLE_DONE
