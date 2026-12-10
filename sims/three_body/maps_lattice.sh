#!/bin/sh
# One 4K map (2160 x 3840 points, x3 = -2.0 .. 0.45, y3 = 1.3 .. 5.6556) for one value of the speed of light, filled
# in progressively: every 16th point first, then every 8th, 4th, 2nd and finally every point; each level takes over
# the points of the coarser levels (pyth_lc --grid 1 --lattice S, results in OUTDIR/map.bin) and writes pictures of
# the full size, so there is a complete picture after every level.  Restartable (a finished level is skipped, an
# interrupted level continues from the points in map.bin).
#   sh sims/three_body/maps_lattice.sh OUTDIR C THREADS TEND DT ["16 8 4 2 1"] [ORDER (1; 0 = Newton)]
# Output: OUTDIR/<colouring>_t<time>.png (latest level), OUTDIR/levels/<colouring>_t<time>_s<level>.png
OUT=$1; C=$2; TH=$3; TEND=$4; DT=$5; LEVELS=${6:-"16 8 4 2 1"}; ORD=${7:-1}
mkdir -p $OUT/levels
PN="--c $C --pn-order $ORD --pn-limit 1e30"; [ "$ORD" = 0 ] && PN=""
for S in $LEVELS; do
  [ -f $OUT/levels/done_$S ] && continue
  NX=$((2160 / S)); NY=$((3840 / S))
  X1=$(awk -v n=$NX -v s=$S 'BEGIN{printf "%.12f", -2.0 + n*s*2.45/2160}'); Y1=$(awk -v n=$NY -v s=$S 'BEGIN{printf "%.12f", 1.3 + n*s*2.45/2160}')
  echo "$(date '+%m/%d %H:%M') level $S started" >> $OUT/progress.txt
  ./target/release/pyth_lc --grid 1 --gx -2.0,$X1,$NX --gy 1.3,$Y1,$NY --threads $TH --type f64 --tol 1e-13 \
    --tend $TEND --dt-out $DT --vmax ${VMAX:-15} --max-wall ${MAXWALL:-5} $PN --lattice $S --out $OUT/map > $OUT/level_$S.log 2>&1 || exit 1
  for f in $OUT/map_*_t*.ppm; do
    b=${f##*/map_}; b=${b%.ppm}
    ffmpeg -y -loglevel error -i $f $OUT/levels/${b}_s$S.png && cp $OUT/levels/${b}_s$S.png $OUT/$b.png && rm -f $f
  done
  touch $OUT/levels/done_$S
  echo "$(date '+%m/%d %H:%M') level $S done" >> $OUT/progress.txt
done
