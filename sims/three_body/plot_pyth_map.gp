# Escape map of the Newtonian Pythagorean problem in the initial position of mass 3 (data: map_xy3.sh).
#   gnuplot sims/three_body/plot_pyth_map.gp
if (!exists("f")) f = 'run/map/xy3.txt'
set terminal pngcairo size 1800,860 font 'DejaVu Sans,13'
set output 'sims/three_body/fig/pyth_map_xy3.png'
set multiplot layout 1,2 title 'Newtonian Pythagorean problem: outcome at t = 100 as a function of the initial position of mass 3 (81 x 81 points, masses 4 and 5 fixed)'
set size ratio -1; set xlabel 'initial x of mass 3'; set ylabel 'initial y of mass 3'
set xrange [0.49375:1.50625]; set yrange [2.49375:3.50625]; set tics out
# 0 failed (collision), 1 none, 2 mass 3, 3 mass 4, 4 mass 5
idx(e) = (e < 0 ? 0 : (e == 0 ? 1 : e - 1))
set palette maxcolors 5 defined (0 '#000000', 1 '#d9d9d9', 2 '#2a9d55', 3 '#1f6fd0', 4 '#e8651a')
set cbrange [-0.5:4.5]; set cbtics ('failed' 0, 'none' 1, 'mass 3' 2, 'mass 4' 3, 'mass 5' 4)
set title 'which body has escaped'
set label 1 at 1,3 point pt 2 ps 2 lc rgb '#ffffff' front
plot f u 1:2:(idx($3)) w image notitle
set palette defined (0 '#f7f7f7', 0.01 '#fde8c8', 1.5 '#f08a3c', 3 '#b3243a', 5 '#3b0f3f') maxcolors 0
set cbrange [0:5]; set cbtics auto
set title 'asymptotic speed of the escaper (0 = none)'
plot f u 1:2:($4 > 5 ? 5 : $4) w image notitle
unset multiplot
