#!/bin/sh
# Idea (2026-12-09): keep the grid of initial positions fixed and change the speed of light c of the 1PN equations
# (taken as a mathematical model, integrated through close encounters without the validity stop), from large c
# (Newtonian limit) to small c; one picture per c, joined into an animation.  All the numerics are in Rust.
#   sh sims/three_body/maps_csweep.sh OUTDIR STRIDE THREADS T "c1 c2 c3 ..." [ORDER (1)]
# STRIDE as in maps_three.sh; T: the time of the pictures; the list of c in the order of the animation.
# Example (about 100 frames, c from 1e5 down to 30 in equal steps of log c):
#   CS=$(awk 'BEGIN{for(k=0;k<100;k++) printf "%.6g ", 10^(5 - k*(5-log(30)/log(10))/99)}')
#   sh sims/three_body/maps_csweep.sh run/csweep 32 2 20 "$CS"
# Output: OUTDIR/c_<k>.pts (restartable), OUTDIR/sweep_<colouring>.mp4 and OUTDIR/sweep_all.mp4 (2 x 2 colourings).
OUT=$1; ST=$2; TH=$3; T=$4; CS=$5; ORD=${6:-1}
mkdir -p $OUT/frames
NX=$((2160 / ST)); NY=$((3840 / ST)); PX=$(( ST > 16 ? ST / 4 : 4 ))
X1=$(awk -v n=$NX -v s=$ST 'BEGIN{printf "%.12f", -2.0 + n*s*2.45/2160}'); Y1=$(awk -v n=$NY -v s=$ST 'BEGIN{printf "%.12f", 1.3 + n*s*2.45/2160}')
k=0
for C in $CS; do
  k=$((k+1)); K=$(printf "%04d" $k)
  ./target/release/pyth_lc --grid 1 --gx -2.0,$X1,$NX --gy 1.3,$Y1,$NY --threads $TH --type f64 --tol 1e-13 \
    --tend $T --dt-out $T --px $PX --max-wall ${MAXWALL:-60} --c $C --pn-order $ORD --pn-limit 1e30 --out $OUT/c_$K 2>&1 | tail -n 1
  echo "$K $C" >> $OUT/clist.txt
  for col in ftle pos3 shape pair; do
    ffmpeg -y -loglevel error -i $OUT/c_${K}_${col}_t*.ppm -vf "drawtext=text='c = $C':x=10:y=10:fontsize=28:fontcolor=white:box=1:boxcolor=black@0.5" $OUT/frames/${col}_$K.png
    rm -f $OUT/c_${K}_${col}_t*.ppm
  done
done
for col in ftle pos3 shape pair; do
  ffmpeg -y -loglevel error -framerate 10 -i $OUT/frames/${col}_%04d.png -vf "pad=ceil(iw/2)*2:ceil(ih/2)*2" -c:v libx264 -pix_fmt yuv420p -crf 18 $OUT/sweep_$col.mp4
done
ffmpeg -y -loglevel error -framerate 10 -i $OUT/frames/ftle_%04d.png -framerate 10 -i $OUT/frames/pos3_%04d.png -framerate 10 -i $OUT/frames/shape_%04d.png \
  -framerate 10 -i $OUT/frames/pair_%04d.png -filter_complex "[0][1]hstack[a];[2][3]hstack[b];[a][b]vstack,pad=ceil(iw/2)*2:ceil(ih/2)*2" -c:v libx264 -pix_fmt yuv420p -crf 18 $OUT/sweep_all.mp4
echo "movies: $OUT/sweep_{ftle,pos3,shape,pair,all}.mp4"
