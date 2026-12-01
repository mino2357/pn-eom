#!/bin/sh
# Census of close approaches (Newton, Levi-Civita regularized pyth_lc) on a grid of initial positions of mass 3.
# For every point and every time window [0,20), [20,40), [40,60): the pericentre passage with the smallest
# osculating pericentre distance q (any pair).  Binary-collision curves show up as valleys of log q.
#   sh sims/three_body/census_log.sh OUT X0 X1 NX Y0 Y1 NY [JOBS (1)]
# OUT.log rows: i j x y escaper t_escape  then for each window: q pair_a pair_b t h_z  (q = 9 if no passage)
# Coarse to fine (strides 8, 4, 2, 1), restartable like map_xy3_log.sh.
OUT=$1; X0=$2; X1=$3; NX=$4; Y0=$5; Y1=$6; NY=$7; P=${8:-1}
touch $OUT.log
cat > $OUT.one.sh <<'EOS'
#!/bin/sh
ulimit -v 1000000
LOG=$1; i=$2; j=$3; x=$4; y=$5
r=$(timeout 900 ./target/release/pyth_lc --type dd --tol 1e-22 --tend 60 --y0 $x,$y,0,-2,-1,0,1,-1,0 --escape-stop 1 --peri-rmax 0.5 2>/dev/null | awk '
  BEGIN { for (w = 0; w < 3; w++) { q[w] = 9; s[w] = "0 0 0 0" } es = -1; te = 0 }
  /peri:/ { w = int($2 / 20); if (w < 3 && $6 < q[w]) { q[w] = $6; s[w] = $3 " " $4 " " $2 " " $5 } }
  /outcome: escape/ { es = $6; te = $NF } /outcome: none/ { es = 0 }
  END { printf "%d %s", es, te; for (w = 0; w < 3; w++) printf " %s %s", q[w], s[w] }')
echo "$i $j $x $y $r" >> $LOG
EOS
awk -v x0=$X0 -v x1=$X1 -v nx=$NX -v y0=$Y0 -v y1=$Y1 -v ny=$NY 'FNR==NR {done[$1" "$2]=1; next} END{
  for (s=8; s>=1; s/=2) for (i=0;i<=nx;i++) for (j=0;j<=ny;j++)
    if (i%s==0 && j%s==0 && (s==8 || i%(2*s)!=0 || j%(2*s)!=0) && !((i" "j) in done))
      printf "%d %d %.10f %.10f\n", i, j, x0+(x1-x0)*i/nx, y0+(y1-y0)*j/ny}' $OUT.log /dev/null |
xargs -P $P -L 1 sh $OUT.one.sh $OUT.log
echo CENSUS_DONE
