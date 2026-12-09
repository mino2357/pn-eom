#!/bin/sh
# Newton, 1PN and 2PN side by side on the same grid of initial positions of mass 3, with four colourings
# (FTLE, position of mass 3, shape of the triangle, close pair).  All the numerics are in Rust (pyth_lc --grid 1);
# this script only starts the three runs and joins the pictures with ffmpeg.
#   sh sims/three_body/maps_three.sh OUTDIR C STRIDE THREADS [TEND (40)] [DT (10)] [MODELS ("N 1 2")]
# STRIDE: spacing of the points in pixels of the 2160 x 3840 picture of x3 = -2.0 .. 0.45, y3 = 1.3 .. 5.6556 (32 or 64).
# The 1PN / 2PN runs are carried through close encounters (no validity stop); a run is abandoned after MAXWALL seconds
# (default 60 for Newton and 1PN, 3600 for 2PN; an ordinary point takes 0.02 s, 0.1 s and 25 s) and its later frames are grey.
# Restartable: points already in OUTDIR/<model>.pts are skipped.  Pictures: OUTDIR/three_<colouring>_tNNN.N.png
# (Newton | 1PN | 2PN) and OUTDIR/all_tNNN.N.png (rows: the four colourings).
OUT=$1; C=$2; ST=$3; TH=$4; TEND=${5:-40}; DT=${6:-10}; MODELS=${7:-"N 1 2"}
mkdir -p $OUT
NX=$((2160 / ST)); NY=$((3840 / ST)); PX=$(( ST > 16 ? ST / 4 : 4 ))
X1=$(awk -v n=$NX -v s=$ST 'BEGIN{printf "%.12f", -2.0 + n*s*2.45/2160}'); Y1=$(awk -v n=$NY -v s=$ST 'BEGIN{printf "%.12f", 1.3 + n*s*2.45/2160}')
for M in $MODELS; do
  case $M in
    N) OPT=""; MW=${MAXWALL:-60} ;;
    1) OPT="--c $C --pn-order 1 --pn-limit 1e30"; MW=${MAXWALL:-60} ;;
    2) OPT="--c $C --pn-order 2 --pn-limit 1e30"; MW=${MAXWALL:-3600} ;;
  esac
  ./target/release/pyth_lc --grid 1 --gx -2.0,$X1,$NX --gy 1.3,$Y1,$NY --threads $TH --type f64 --tol 1e-13 \
    --tend $TEND --dt-out $DT --px $PX --max-wall $MW $OPT --out $OUT/m$M 2>&1 | tail -n 2
done
# join: one row per colouring, columns Newton | 1PN | 2PN (missing models are skipped)
for f in $OUT/mN_ftle_t*.ppm; do
  t=${f##*_t}; t=${t%.ppm}; rows=""
  for col in ftle pos3 shape pair; do
    ins=""; n=0
    for M in N 1 2; do [ -f $OUT/m${M}_${col}_t$t.ppm ] && { ins="$ins -i $OUT/m${M}_${col}_t$t.ppm"; n=$((n+1)); }; done
    if [ $n -gt 1 ]; then ffmpeg -y -loglevel error $ins -filter_complex "hstack=inputs=$n" $OUT/three_${col}_t$t.png
    else ffmpeg -y -loglevel error $ins $OUT/three_${col}_t$t.png; fi
    rows="$rows -i $OUT/three_${col}_t$t.png"
  done
  ffmpeg -y -loglevel error $rows -filter_complex "vstack=inputs=4" $OUT/all_t$t.png
done
echo "pictures: $OUT/three_{ftle,pos3,shape,pair}_tNNN.N.png, $OUT/all_tNNN.N.png"
