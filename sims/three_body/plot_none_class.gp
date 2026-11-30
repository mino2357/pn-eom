# Classification of the runs with no escape by t = 100 (classify_final.py), on the map grids.
# gnuplot -e "IN='run/cls/zoom2_grid.txt'; CLS='run/cls/zoom2_none.cls'; OUT='...png'; TTL='...'" plot_none_class.gp
# IN rows: x y escaper class t_ret a_out e_out (escaper 0 = none; class/t_ret only for escaper 0)
set terminal pngcairo size 2000,2000 font 'DejaVu Sans,14'
set output OUT
set multiplot layout 2,2 title TTL
set tics out
set xlabel 'initial x of mass 3'; set ylabel 'initial y of mass 3'
set autoscale xfix; set autoscale yfix
set title 'escape by t = 100, or the state at t = 100'
# 0..2 escapes (mass 3,4,5, pale), 3 interacting, 4 escape under way, 5 excursion, 6 stable hierarchy
f(e,c) = (e > 0 ? e - 3 : c + 2)
set palette maxcolors 7 defined (0 '#b9dfc6', 1 '#b8cdee', 2 '#f6c9a8', 3 '#000000', 4 '#e01e5a', 5 '#7b3fa0', 6 '#f2c200')
set cbrange [-0.5:6.5]
set cbtics ('escaped: 3' 0, 'escaped: 4' 1, 'escaped: 5' 2, 'interacting' 3, 'escape under way' 4, 'excursion' 5, 'stable hierarchy' 6)
plot IN u 1:2:(f($3,$4)) w image notitle
set title 'excursions: predicted time of return (log scale)'
set palette defined (0 '#fde8c8', 0.3 '#f08a3c', 0.6 '#b3243a', 1 '#2a0a3a') maxcolors 0
set logscale cb; set cbrange [100:3000]; set cbtics auto; set format cb '%g'
plot IN u 1:2:(($3 == 0 && $4 == 3) ? $5 : 1/0) w image notitle
unset logscale cb
set title 'excursions: number with predicted return time t_{ret}'
set xlabel 'log_{10} t_{ret}'; set ylabel 'count per bin (0.05 in log_{10})'; set xrange [2:4.5]; set yrange [0:*]; set format x '%g'
bw = 0.05; bin(t) = bw*(floor(log10(t)/bw) + 0.5)
set boxwidth bw; set style fill solid 0.8 noborder
plot CLS u (bin($16)):($3 == 3 ? 1 : 0) smooth freq w boxes lc rgb '#7b3fa0' notitle
set yrange [*:*]
set title 'outer orbit: 1 - e_{out} and pericentre q_{out}/a_{in} (excursions)'
set xlabel '1 - e_{out}'; set ylabel 'q_{out} / a_{in}'; set logscale xy; set xrange [1e-5:1]; set yrange [1e-4:30]; set format y '%g'; set format x '10^{%L}'
plot CLS u (1 - $11):($3 == 3 ? $14 : 1/0) w p pt 7 ps 0.6 lc rgb '#7b3fa0' t 'excursion', \
     CLS u (1 - $11):($3 == 3 ? $15 : 1/0) w p pt 7 ps 0.3 lc rgb '#f2c200' t 'Mardling-Aarseth stability limit Y_{MA}'
