#!/bin/sh
# Picture of a map_xy3_log.sh run from the points computed so far (a missing point takes the value of the nearest
# coarser grid point already computed).
#   sh sims/three_body/map_partial_log.sh OUT X0 X1 NX Y0 Y1 NY PNG [SIZE]
OUT=$1; X0=$2; X1=$3; NX=$4; Y0=$5; Y1=$6; NY=$7; PNG=$8; SZ=${9:-1500}
ulimit -v 3000000   # keep the drawing under 3 GB
n=$(wc -l < $OUT.log)
awk -v nx=$NX -v ny=$NY 'NF>=9 {e[$1","$2]=$5; v[$1","$2]=$6}
  END { for (i=0;i<=nx;i++) { for (j=0;j<=ny;j++) { es=-2; vi=0
          for (s=1; s<=8; s*=2) { k=(i-i%s)","(j-j%s); if (k in e) { es=e[k]; vi=v[k]; break } }
          printf "%d %d %d %s\n", i, j, es, vi } print "" } }' $OUT.log > $OUT.partial
gnuplot -e "
set terminal pngcairo size $SZ,$SZ font 'DejaVu Sans,13'; set output '$PNG';
set multiplot layout 2,1 title 'Newtonian Pythagorean problem: outcome at t = 100 against the initial position of mass 3 ($n of $(( (NX+1)*(NY+1) )) points)';
X(i) = $X0 + ($X1 - $X0)*i/$NX; Y(j) = $Y0 + ($Y1 - $Y0)*j/$NY;
set xlabel 'initial x of mass 3'; set ylabel 'initial y of mass 3'; set xrange [$X0:$X1]; set yrange [$Y0:$Y1]; set tics out;
idx(e) = (e < -1 ? 0 : (e <= 0 ? 1 : e - 1));
set palette maxcolors 5 defined (0 '#ffffff', 1 '#d9d9d9', 2 '#2a9d55', 3 '#1f6fd0', 4 '#e8651a'); set cbrange [-0.5:4.5];
set cbtics ('not yet' 0, 'none' 1, 'mass 3' 2, 'mass 4' 3, 'mass 5' 4);
set title 'which body has escaped';
plot '$OUT.partial' u (X(\$1)):(Y(\$2)):(idx(\$3)) w image notitle;
set palette defined (0 '#f7f7f7', 0.01 '#fde8c8', 1.5 '#f08a3c', 3 '#b3243a', 5 '#3b0f3f') maxcolors 0; set cbrange [0:5]; set cbtics auto;
set title 'asymptotic speed of the escaper (0 = none)';
plot '$OUT.partial' u (X(\$1)):(Y(\$2)):(\$4 > 5 ? 5 : \$4) w image notitle"
echo $n
