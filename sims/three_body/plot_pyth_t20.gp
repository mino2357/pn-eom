# Orbits of the Pythagorean problem for t <= 20 (double-double, GBS, tolerance 1e-24, c = 3000).
#   pyth --model N --tol 1e-24 --tend 20 --out run/t20/N_gbs ; ... 1pn_gbs, 2pn_gbs (see docs/pyth_long.md, Sect. 6)
#   gnuplot sims/three_body/plot_pyth_t20.gp
if (!exists("run")) run = 'run/t20'
set terminal pngcairo size 1700,850 font 'DejaVu Sans,13' linewidth 1.2
set output 'sims/three_body/fig/pyth_t20_orbits.png'
C3 = '#2a9d55'; C4 = '#1f6fd0'; C5 = '#e8651a'; NEWT = '#888888'
$START << EOD
1 3
-2 -1
1 -1
EOD
set multiplot layout 1,2 title 'Pythagorean three-body problem, t <= 20 (G = 1, masses 3, 4, 5; double-double, GBS, tolerance 1e-24)'
set size ratio -1; set xrange [-3.6:3.6]; set yrange [-3.6:3.6]
set xlabel 'x'; set ylabel 'y'; set grid lc rgb '#dddddd'; set key top left
set title 'orbits: Newton (grey, underneath), 1PN (thin black) and 2PN (colour), c = 3000'
set label 1 'm = 3' at 1.1,3.15; set label 2 'm = 4' at -2.9,-1.25; set label 3 'm = 5' at 1.1,-1.25
plot run.'/N_gbs.orb' u 2:3 w l lc rgb NEWT lw 4 t 'Newton', '' u 4:5 w l lc rgb NEWT lw 4 notitle, '' u 6:7 w l lc rgb NEWT lw 4 notitle, \
     run.'/1pn_gbs.orb' u 2:3 w l lc rgb '#000000' lw 1.6 t '1PN', '' u 4:5 w l lc rgb '#000000' lw 1.6 notitle, '' u 6:7 w l lc rgb '#000000' lw 1.6 notitle, \
     run.'/2pn_gbs.orb' u 2:3 w l lc rgb C3 lw 0.8 t '2PN, mass 3', '' u 4:5 w l lc rgb C4 lw 0.8 t '2PN, mass 4', '' u 6:7 w l lc rgb C5 lw 0.8 t '2PN, mass 5', \
     $START u 1:2 w p pt 7 ps 1.5 lc rgb '#000000' t 'start (at rest)'
unset label 1; unset label 2; unset label 3
set size noratio; set autoscale; set logscale y; set format y '10^{%T}'
set xrange [0:20]; set yrange [1e-14:1e1]; set xlabel 't'; set ylabel 'max_a |Δr_a|'; set key bottom right
set title 'position differences between the orders (largest of the three bodies)'
d(i) = sqrt((column(i)-column(i+19))**2 + (column(i+1)-column(i+20))**2 + (column(i+2)-column(i+21))**2)
dmax(n) = (a = d(2), b = d(5), cc = d(8), (a > b ? (a > cc ? a : cc) : (b > cc ? b : cc)))
j(a, b) = sprintf('< paste %s/%s.dat %s/%s.dat | grep -v "#"', run, a, run, b)
plot j('1pn_gbs', 'N_gbs') u 1:(dmax(0)) w l lc rgb C4 lw 2 t '|1PN - Newton|', \
     j('2pn_gbs', '1pn_gbs') u 1:(dmax(0)) w l lc rgb C5 lw 2 t '|2PN - 1PN|', \
     j('c3000_3pn-pair', '2pn_gbs') u 1:(dmax(0)) w l lc rgb C3 lw 2 t '|(2PN + two-body 3PN) - 2PN|'
unset multiplot
