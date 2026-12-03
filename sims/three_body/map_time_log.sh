#!/bin/sh
# Escape map of a map_xy3_log.sh run coloured by the time of escape (top) and the escaper restricted to escapes before
# TCUT (bottom; later escapes and no escape in grey).  Missing points take the value of the nearest coarser grid point.
#   sh sims/three_body/map_time_log.sh OUT X0 X1 NX Y0 Y1 NY PNG [TCUT (40)]
ulimit -v 3000000
OUT=$1; X0=$2; X1=$3; NX=$4; Y0=$5; Y1=$6; NY=$7; PNG=$8; TC=${9:-40}
n=$(wc -l < $OUT.log)
awk -v nx=$NX -v ny=$NY 'NF>=9 {e[$1","$2]=$5; t[$1","$2]=$9}
  END { for (i=0;i<=nx;i++) { for (j=0;j<=ny;j++) { es=-2; td=0
          for (s=1; s<=8; s*=2) { k=(i-i%s)","(j-j%s); if (k in e) { es=e[k]; td=t[k]; break } }
          printf "%d %d %d %s\n", i, j, es, td } print "" } }' $OUT.log > $OUT.tpartial
gnuplot -e "
set terminal pngcairo size 2000,2000 font 'DejaVu Sans,13'; set output '$PNG';
set multiplot layout 2,1 title 'Newtonian Pythagorean problem, initial position of mass 3 ($n of $(( (NX+1)*(NY+1) )) points)';
X(i) = $X0 + ($X1 - $X0)*i/$NX; Y(j) = $Y0 + ($Y1 - $Y0)*j/$NY;
set xlabel 'initial x of mass 3'; set ylabel 'initial y of mass 3'; set xrange [$X0:$X1]; set yrange [$Y0:$Y1]; set tics out;
set format x '%.7f'; set format y '%.8f';
set title 'time of escape (white: no escape by t = 100)';
set palette defined (0 '#fde8c8', 0.15 '#f08a3c', 0.4 '#b3243a', 0.7 '#3b0f3f', 1 '#0b0b2a'); set cbrange [0:100];
plot '$OUT.tpartial' u (X(\$1)):(Y(\$2)):(\$3 > 0 ? \$4 : 1/0) w image notitle;
idx(e,t) = (e < -1 ? 0 : (e <= 0 || t > $TC ? 1 : e - 1));
set palette maxcolors 5 defined (0 '#ffffff', 1 '#d9d9d9', 2 '#2a9d55', 3 '#1f6fd0', 4 '#e8651a'); set cbrange [-0.5:4.5];
set cbtics ('not yet' 0, 'later / none' 1, 'mass 3' 2, 'mass 4' 3, 'mass 5' 4);
set title 'which body escapes before t = $TC';
plot '$OUT.tpartial' u (X(\$1)):(Y(\$2)):(idx(\$3,\$4)) w image notitle"
