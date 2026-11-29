#!/bin/sh
# Escape map of the Newtonian Pythagorean problem in the initial position (x, y) of mass 3 (t <= TEND).
#   sh sims/three_body/map_xy3.sh OUT X0 X1 NX Y0 Y1 NY [TEND]
# OUT: rows  x y escaper v_inf vmax max|dE| t_detect  (blank line after each column of the grid; (NX+1) x (NY+1) points)
# escaper: 3, 4, 5 (0 = none by TEND, -1 = the run failed).  Each run stops as soon as an escape is detected
# (pyth --escape-stop 1: hyperbolic, receding, farther than 15 and than five times the size of the remaining bound pair).
# The points are computed from a coarse grid to the full one (strides 8, 4, 2, 1), one file per point in OUT.parts,
# so that a partial picture can be drawn at any time (map_partial.sh); points already present are not recomputed.
OUT=$1; X0=$2; X1=$3; NX=$4; Y0=$5; Y1=$6; NY=$7; T=${8:-100}
TMP=$OUT.parts; mkdir -p $TMP
cat > $TMP/one.sh <<'EOS'
#!/bin/sh
TMP=$1; T=$2; i=$3; j=$4; x=$5; y=$6
./target/release/pyth --model N --type dd --tol 1e-22 --tend $T --dt-out $T --y0 $x,$y,0,-2,-1,0,1,-1,0 --escape-stop 1 2>/dev/null | awk -v x=$x -v y=$y '
  /largest speed/ {v=$3} /max \|E/ {e=$6}
  /outcome: escape/ {es=$6; vi=$8; td=$NF; ok=1}
  /outcome: none/ {es=0; vi=0; td=0; ok=1}
  END { if (!ok) {es=-1; vi=0; td=0} printf "%s %s %d %.5f %s %s %s\n", x, y, es, vi, v+0, e+0, td }' > $TMP/q_${i}_$j
mv $TMP/q_${i}_$j $TMP/p_${i}_$j
EOS
awk -v x0=$X0 -v x1=$X1 -v nx=$NX -v y0=$Y0 -v y1=$Y1 -v ny=$NY 'BEGIN{
  for (s=8; s>=1; s/=2) for (i=0;i<=nx;i++) for (j=0;j<=ny;j++)
    if (i%s==0 && j%s==0 && (s==8 || i%(2*s)!=0 || j%(2*s)!=0)) printf "%d %d %.8f %.8f\n", i, j, x0+(x1-x0)*i/nx, y0+(y1-y0)*j/ny}' |
while read i j x y; do [ -s $TMP/p_${i}_$j ] || echo "$i $j $x $y"; done |
xargs -P 8 -L 1 sh $TMP/one.sh $TMP $T
for i in $(seq 0 $NX); do for j in $(seq 0 $NY); do cat $TMP/p_${i}_$j 2>/dev/null; done; echo; done > $OUT
echo MAP_DONE
