# Newtonian Pythagorean problem with the initial y coordinate of mass 3 lowered in steps of 0.01 (t <= 20).
#   for k in 0..10: pyth --model N --type dd --tol 1e-24 --tend 20 --dy 1:-0.0k --out run/dy/k0k   (docs/pyth_perturb.md)
#   gnuplot sims/three_body/plot_pyth_dy.gp
if (!exists("run")) run = 'run/dy'
C3 = '#2a9d55'; C4 = '#1f6fd0'; C5 = '#e8651a'
set terminal pngcairo size 1800,1380 font 'DejaVu Sans,12' linewidth 1.1
set output 'sims/three_body/fig/pyth_dy_orbits.png'
set multiplot layout 3,4 title 'Newtonian Pythagorean problem, t <= 20: initial y of mass 3 lowered from 3.00 in steps of 0.01 (double-double, GBS, tolerance 1e-24)'
set size ratio -1; set xrange [-3.6:3.6]; set yrange [-3.6:3.6]; set grid lc rgb '#dddddd'
set xtics 1; set ytics 1; unset key
do for [k=0:10] {
  f = sprintf('%s/k%02d', run, k)
  set title sprintf('y_3(0) = %.2f', 3 - 0.01*k)
  if (k == 0) { set key top left } else { unset key }
  plot f.'.orb' u 2:3 w l lc rgb C3 t 'mass 3', '' u 4:5 w l lc rgb C4 t 'mass 4', '' u 6:7 w l lc rgb C5 t 'mass 5'
}
# last panel: all orbits of mass 3 on top of each other
set title 'mass 3, all eleven runs (dark = 3.00, light = 2.90)'; unset key
plot for [k=0:10] sprintf('%s/k%02d.orb', run, k) u 2:3 w l lc rgb hsv2rgb(0.38, 1.0 - 0.07*k, 0.25 + 0.065*k)
unset multiplot

set terminal pngcairo size 1800,750 font 'DejaVu Sans,13' linewidth 1.3
set output 'sims/three_body/fig/pyth_dy_diff.png'
set multiplot layout 1,3 title 'Newtonian Pythagorean problem, t <= 20: effect of lowering the initial y of mass 3'
set size noratio; set autoscale; set xtics auto; set ytics auto; set grid lc rgb '#dddddd'
set logscale y; set format y '10^{%T}'
d(i) = sqrt((column(i)-column(i+19))**2 + (column(i+1)-column(i+20))**2 + (column(i+2)-column(i+21))**2)
dmax(n) = (a = d(2), b = d(5), cc = d(8), (a > b ? (a > cc ? a : cc) : (b > cc ? b : cc)))
j(k) = sprintf('< paste %s/k%02d.dat %s/k00.dat | grep -v "#"', run, k, run)
set xlabel 't'; set ylabel 'max_a |r_a - r_a (y_3 = 3.00)|'; set xrange [0:20]; set yrange [5e-3:10]; set key bottom right
set title 'distance from the unperturbed solution'
plot for [k in '1 2 3 5 7 10'] j(k+0) u 1:(dmax(0)) w l lw 1.6 t sprintf('y_3(0) = %.2f', 3 - 0.01*k)
set xlabel 'initial y of mass 3'; set xrange [2.895:3.005]; set xtics 0.02; set key top left
set ylabel 'distance'; set yrange [1e-6:1]
set title 'closest approaches during t <= 20'
plot run.'/summary.txt' u 2:3 w lp pt 7 lc rgb C5 t 'masses 4 and 5', '' u 2:5 w lp pt 5 lc rgb C4 t 'masses 3 and 5'
set ylabel 'speed'; set yrange [10:3000]; set title 'largest speed of a body'
plot run.'/summary.txt' u 2:7 w lp pt 7 lc rgb '#000000' notitle
unset multiplot
