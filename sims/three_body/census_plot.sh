#!/bin/sh
# Pictures of a census_log.sh run: log10 of the smallest pericentre distance in each time window (binary-collision
# curves are the dark valleys) and the pair that makes it.  Missing points take the nearest coarser grid point.
#   sh sims/three_body/census_plot.sh OUT X0 X1 NX Y0 Y1 NY PNG
ulimit -v 3000000
OUT=$1; X0=$2; X1=$3; NX=$4; Y0=$5; Y1=$6; NY=$7; PNG=$8
n=$(wc -l < $OUT.log)
awk -v nx=$NX -v ny=$NY 'NF>=21 {k=$1","$2; r[k]=$5" "$7" "$8$9" "$12" "$13$14" "$17" "$18$19}
  END { for (i=0;i<=nx;i++) { for (j=0;j<=ny;j++) { v="-2 9 0 9 0 9 0"
          for (s=1; s<=8; s*=2) { k=(i-i%s)","(j-j%s); if (k in r) { v=r[k]; break } }
          print i, j, v } print "" } }' $OUT.log > $OUT.partial
gnuplot -e "
set terminal pngcairo size 2000,2000 font 'DejaVu Sans,14'; set output '$PNG';
set multiplot layout 2,2 title 'Close approaches in the plane of the initial position of mass 3 (Newton, regularized; $n of $(( (NX+1)*(NY+1) )) points)';
X(i) = $X0 + ($X1 - $X0)*i/$NX; Y(j) = $Y0 + ($Y1 - $Y0)*j/$NY;
set xrange [$X0:$X1]; set yrange [$Y0:$Y1]; set tics out; set xlabel 'initial x of mass 3'; set ylabel 'initial y of mass 3';
set palette defined (0 '#0b0b2a', 0.25 '#3b0f3f', 0.45 '#b3243a', 0.65 '#f08a3c', 0.85 '#fde8c8', 1 '#ffffff'); set cbrange [-8:0];
set cblabel 'log_{10} q_{min}';
set title 'smallest pericentre distance, 0 <= t < 20';  plot '$OUT.partial' u (X(\$1)):(Y(\$2)):(log10(\$4)) w image notitle;
set title 'smallest pericentre distance, 20 <= t < 40'; plot '$OUT.partial' u (X(\$1)):(Y(\$2)):(\$6 < 9 ? log10(\$6) : 1/0) w image notitle;
set title 'smallest pericentre distance, 40 <= t < 60'; plot '$OUT.partial' u (X(\$1)):(Y(\$2)):(\$8 < 9 ? log10(\$8) : 1/0) w image notitle;
unset cblabel;
idx(e) = (e < -1 ? 0 : (e <= 0 ? 1 : e - 1));
set palette maxcolors 5 defined (0 '#ffffff', 1 '#d9d9d9', 2 '#2a9d55', 3 '#1f6fd0', 4 '#e8651a'); set cbrange [-0.5:4.5];
set cbtics ('not yet' 0, 'none / failed' 1, 'mass 3' 2, 'mass 4' 3, 'mass 5' 4);
set title 'escaper (by t = 60)'; plot '$OUT.partial' u (X(\$1)):(Y(\$2)):(idx(\$3)) w image notitle"
echo $n
