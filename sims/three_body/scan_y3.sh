#!/bin/sh
# Newtonian Pythagorean problem: scan of the initial y coordinate of mass 3 (double-double, GBS, tolerance 1e-24).
#   sh sims/three_body/scan_y3.sh OUTDIR TEND "list of dy values"
# One line per run in OUTDIR/scan.txt:
#   1 dy  2 y3(0)  3 q45  4 hz45  5 t45  6 vmax  7-12 x3 y3 x4 y4 x5 y5 at TEND  13 max|dE/E|
#   14 escaping mass (3, 4, 5; 0 = none)  15 time at which it is farther than 20 from both others
#   16 direction of the escaper seen from the centre of mass of the other two at TEND (degrees)
# q45, hz45, t45: osculating periapsis distance, angular momentum and time of the closest step of masses 4 and 5.
OUT=$1; TEND=$2; LIST=$3
mkdir -p $OUT
cat > $OUT/one.sh <<'EOS'
#!/bin/sh
OUT=$1; TEND=$2; d=$3
./target/release/pyth --model N --type dd --tol 1e-24 --tend $TEND --dt-out $TEND --dy 1:$d --out $OUT/tmp_$d > $OUT/tmp_$d.log
esc=$(awk 'NR>2 { if ($3>20 && $4>20) {print 3, $1; f=1; exit} if ($3>20 && $5>20) {print 4, $1; f=1; exit} if ($4>20 && $5>20) {print 5, $1; f=1; exit} } END {if (!f) print 0, 0}' $OUT/tmp_$d.steps)
awk -v d=$d -v esc="$esc" '
  /osculating orbit of masses 4 and 5/ {t=$14; sub(/,/,"",t); q=$21; sub(/,/,"",q); h=$24}
  /largest speed/ {v=$3}
  /max \|E/ {e=$6}
  /final state/ {x3=$3; y3=$4; x4=$6; y4=$7; x5=$9; y5=$10}
  END { split(esc, s, " "); ang=0
        if (s[1]==3) ang=atan2(y3-(4*y4+5*y5)/9, x3-(4*x4+5*x5)/9)
        if (s[1]==4) ang=atan2(y4-(3*y3+5*y5)/8, x4-(3*x3+5*x5)/8)
        if (s[1]==5) ang=atan2(y5-(3*y3+4*y4)/7, x5-(3*x3+4*x4)/7)
        printf "%s %.12f %s %s %s %s %.12e %.12e %.12e %.12e %.12e %.12e %s %s %s %.6f\n", d, 3+d, q, h, t, v, x3, y3, x4, y4, x5, y5, e, s[1], s[2], ang*57.29577951308232}' $OUT/tmp_$d.log > $OUT/r_$d.txt
rm -f $OUT/tmp_$d.dat $OUT/tmp_$d.orb $OUT/tmp_$d.steps $OUT/tmp_$d.log
EOS
echo $LIST | tr ' ' '\n' | grep . | xargs -P 8 -I{} sh $OUT/one.sh $OUT $TEND {}
cat $OUT/r_*.txt | sort -g -k2 > $OUT/scan.txt
rm -f $OUT/r_*.txt $OUT/one.sh
