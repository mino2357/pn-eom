#!/bin/sh
# Large escape maps (10^6 points and more): same as map_xy3.sh, but the results go to one append-only log
# OUT.log (rows: i j x y escaper v_inf vmax max|dE| t_detect) instead of one file per point.
# Coarse to fine (strides 8, 4, 2, 1); restarting skips the points already in the log.
#   sh sims/three_body/map_xy3_log.sh OUT X0 X1 NX Y0 Y1 NY [TEND] [JOBS (3)]
# Draw the points computed so far with map_partial_log.sh.
OUT=$1; X0=$2; X1=$3; NX=$4; Y0=$5; Y1=$6; NY=$7; T=${8:-100}; P=${9:-3}
touch $OUT.log
cat > $OUT.one.sh <<'EOS'
#!/bin/sh
LOG=$1; T=$2; i=$3; j=$4; x=$5; y=$6
ulimit -v 1000000   # 1 GB per run (a run needs about 40 MB)
# a run longer than 15 min (step size collapsing at a near-collision) is recorded as failed (escaper -1)
r=$(timeout 900 ./target/release/pyth --model N --type dd --tol 1e-22 --tend $T --dt-out $T --y0 $x,$y,0,-2,-1,0,1,-1,0 --escape-stop 1 2>/dev/null | awk -v x=$x -v y=$y '
  /largest speed/ {v=$3} /max \|E/ {e=$6}
  /outcome: escape/ {es=$6; vi=$8; td=$NF; ok=1}
  /outcome: none/ {es=0; vi=0; td=0; ok=1}
  END { if (!ok) {es=-1; vi=0; td=0} printf "%s %s %d %.5f %s %s %s", x, y, es, vi, v+0, e+0, td }')
echo "$i $j $r" >> $LOG
EOS
awk -v x0=$X0 -v x1=$X1 -v nx=$NX -v y0=$Y0 -v y1=$Y1 -v ny=$NY 'FNR==NR {done[$1" "$2]=1; next} END{
  for (s=8; s>=1; s/=2) for (i=0;i<=nx;i++) for (j=0;j<=ny;j++)
    if (i%s==0 && j%s==0 && (s==8 || i%(2*s)!=0 || j%(2*s)!=0) && !((i" "j) in done))
      printf "%d %d %.10f %.10f\n", i, j, x0+(x1-x0)*i/nx, y0+(y1-y0)*j/ny}' $OUT.log /dev/null |
xargs -P $P -L 1 sh $OUT.one.sh $OUT.log $T
echo MAP_DONE
