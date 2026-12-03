#!/bin/sh
# Final states at t = TEND of a list of initial positions of mass 3 (Newton, double-double, tol 1e-22, escape stop).
#   sh sims/three_body/final_states.sh IN OUT [TEND (100)] [JOBS (3)]
# IN: lines "x y"; OUT: lines "x y t_end escaper x1 y1 z1 ... (positions of 3 bodies) vx1 ... (velocities)"
IN=$1; OUT=$2; T=${3:-100}; P=${4:-3}
touch $OUT
cat > $OUT.one.sh <<'EOS'
#!/bin/sh
ulimit -v 1000000
OUT=$1; T=$2; x=$3; y=$4
r=$(timeout 900 ./target/release/pyth --model N --type dd --tol 1e-22 --tend $T --dt-out $T --y0 $x,$y,0,-2,-1,0,1,-1,0 --escape-stop 1 2>/dev/null |
  awk '/t_end =/ {t=$3} /outcome: escape/ {es=$6} /outcome: none/ {es=0} /final state:/ {$1=""; $2=""; s=$0} END {printf "%s %d %s", t, es, s}')
echo "$x $y $r" >> $OUT
EOS
awk -v f=$OUT 'BEGIN {while ((getline l < f) > 0) {split(l, a, " "); d[a[1]" "a[2]] = 1}} !(($1" "$2) in d)' $IN | xargs -P $P -L 1 sh $OUT.one.sh $OUT $T
