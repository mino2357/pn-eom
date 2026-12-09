#!/bin/sh
# Animation in the speed of light: the grid of initial positions of mass 3 is kept fixed and the speed of light c of
# the 1PN equations (taken as a mathematical model, integrated through close encounters without the validity stop)
# is lowered step by step from the Newtonian limit; one picture per value of c.  All the numerics are in Rust
# (pyth_lc --grid 1); this script starts the runs and joins the pictures with ffmpeg.
#   sh sims/three_body/maps_csweep.sh OUTDIR STRIDE THREADS TEND DT "c1 c2 c3 ..." [ORDER (1)]
# STRIDE: spacing of the points in pixels of the 2160 x 3840 picture of x3 = -2.0 .. 0.45, y3 = 1.3 .. 5.6556;
# pictures at t = DT, 2 DT, ..., TEND (one animation per time); the list of c in the order of the animation.
# A run is abandoned after MAXWALL seconds (default 5; an ordinary point takes about 0.1 s) and is grey from then on.
# Restartable: a value of c whose frames exist is skipped, so the script can also be run again just to rebuild the
# movies from the frames made so far.
# Example (121 frames, c from 1e5 down to 10 in equal steps of log c):
#   CS=$(awk 'BEGIN{for(k=0;k<=120;k++) printf "%.5g ", 10^(5 - 4*k/120)}')
#   sh sims/three_body/maps_csweep.sh run/csweep32 32 4 20 10 "$CS"
# Output: OUTDIR/frames/<colouring>_t<time>_<k>.png, OUTDIR/sweep_<colouring>_t<time>.mp4 and
#         OUTDIR/sweep_all_t<time>.mp4 (2 x 2: FTLE, position of mass 3 / shape, close pair).
OUT=$1; ST=$2; TH=$3; TEND=$4; DT=$5; CS=$6; ORD=${7:-1}
mkdir -p $OUT/frames
NX=$((2160 / ST)); NY=$((3840 / ST)); PX=$(( ST > 16 ? ST / 4 : (ST > 4 ? ST / 2 : 2) ))
X1=$(awk -v n=$NX -v s=$ST 'BEGIN{printf "%.12f", -2.0 + n*s*2.45/2160}'); Y1=$(awk -v n=$NY -v s=$ST 'BEGIN{printf "%.12f", 1.3 + n*s*2.45/2160}')
k=0
: > $OUT/clist.txt
for C in $CS; do
  k=$((k+1)); K=$(printf "%04d" $k)
  echo "$K $C" >> $OUT/clist.txt
  [ -f $OUT/frames/done_$K ] && continue
  ./target/release/pyth_lc --grid 1 --gx -2.0,$X1,$NX --gy 1.3,$Y1,$NY --threads $TH --type f64 --tol 1e-13 \
    --tend $TEND --dt-out $DT --px $PX --vmax ${VMAX:-15} --max-wall ${MAXWALL:-5} --c $C --pn-order $ORD --pn-limit 1e30 --out $OUT/c_$K > /dev/null 2>&1
  for f in $OUT/c_${K}_ftle_t*.ppm; do
    t=${f##*_t}; t=${t%.ppm}
    for col in ftle pos3 shape pair; do
      ffmpeg -y -loglevel error -i $OUT/c_${K}_${col}_t$t.ppm \
        -vf "drawtext=text='c = $C   t = ${t#0}':x=8:y=8:fontsize=22:fontcolor=white:box=1:boxcolor=black@0.55" $OUT/frames/${col}_t${t}_$K.png
      rm -f $OUT/c_${K}_${col}_t$t.ppm
    done
  done
  touch $OUT/frames/done_$K
  echo "$(date '+%m/%d %H:%M') frame $K (c = $C) done" >> $OUT/progress.txt
done
# movies from the frames that exist (numbered without gaps from 0001)
for f in $OUT/frames/ftle_t*_0001.png; do
  t=${f##*ftle_t}; t=${t%_0001.png}
  for col in ftle pos3 shape pair; do
    ffmpeg -y -loglevel error -framerate ${FPS:-8} -i $OUT/frames/${col}_t${t}_%04d.png -vf "pad=ceil(iw/2)*2:ceil(ih/2)*2" -c:v libx264 -pix_fmt yuv420p -crf 18 $OUT/sweep_${col}_t$t.mp4
  done
  ffmpeg -y -loglevel error -framerate ${FPS:-8} -i $OUT/frames/ftle_t${t}_%04d.png -framerate ${FPS:-8} -i $OUT/frames/pos3_t${t}_%04d.png \
    -framerate ${FPS:-8} -i $OUT/frames/shape_t${t}_%04d.png -framerate ${FPS:-8} -i $OUT/frames/pair_t${t}_%04d.png \
    -filter_complex "[0][1]hstack[a];[2][3]hstack[b];[a][b]vstack,pad=ceil(iw/2)*2:ceil(ih/2)*2" -c:v libx264 -pix_fmt yuv420p -crf 18 $OUT/sweep_all_t$t.mp4
done
echo "movies: $OUT/sweep_{ftle,pos3,shape,pair,all}_t<time>.mp4"
