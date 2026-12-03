# Figures for the long-time integration of the Pythagorean problem (data: pyth binary, see run_pyth_long.sh).
#   gnuplot -e "run='run'" sims/three_body/plot_pyth_long.gp
if (!exists("run")) run = 'run'
fig = 'sims/three_body/fig/'
set terminal pngcairo size 1500,1500 font 'DejaVu Sans,13' linewidth 1.2
NEWT = '#888888'; C1 = '#1f6fd0'; C2 = '#e8651a'; C3 = '#2a9d55'

# ---------------------------------------------------------------- orbits
set output fig.'pyth_long_orbits.png'
set multiplot layout 2,2 title 'Pythagorean three-body problem (G = 1, masses 3, 4, 5), t <= 100: orbits in the x-y plane'
set size ratio -1
set xlabel 'x'; set ylabel 'y'; set grid lc rgb '#dddddd'
set key top left
set title 'Newton, whole run: mass 3 escapes, masses 4 and 5 form a binary'
plot run.'/N.orb' u 2:3 w l lc rgb C3 t 'mass 3', '' u 4:5 w l lc rgb C1 t 'mass 4', '' u 6:7 w l lc rgb C2 t 'mass 5'
set xrange [-4:4]; set yrange [-4.5:4.5]
set title 'Newton, t <= 62 (interplay before the escape)'
plot run.'/N.orb' u ($1<=62?$2:1/0):3 w l lc rgb C3 t 'mass 3', '' u ($1<=62?$4:1/0):5 w l lc rgb C1 t 'mass 4', '' u ($1<=62?$6:1/0):7 w l lc rgb C2 t 'mass 5'
do for [c in '3000 10000'] {
  set title 'c = '.c.': orbit of mass 3 (the escaping body) at each order'
  set autoscale
  plot run.'/N.orb' u 2:3 w l lc rgb NEWT lw 2 t 'Newton', \
       run.'/c'.c.'_1pn.orb' u 2:3 w l lc rgb C1 t '1PN', \
       run.'/c'.c.'_2pn.orb' u 2:3 w l lc rgb C2 t '2PN', \
       run.'/c'.c.'_3pn-pair.orb' u 2:3 w l lc rgb C3 dt 2 t '2PN + two-body 3PN'
}
unset multiplot

# ---------------------------------------------------------------- differences between the orders
set terminal pngcairo size 1500,1000 font 'DejaVu Sans,13' linewidth 1.2
set output fig.'pyth_long_diff.png'
set multiplot layout 2,2 title 'Position differences between successive orders (largest of the three bodies), double-double, GBS'
set size noratio; set autoscale; set logscale y; set format y '10^{%T}'
set xlabel 't'; set ylabel 'max_a |Δr_a|'; set yrange [1e-22:1e3]; set xrange [0:100]
set key bottom right
# columns of a .dat file: 1 t, 2-10 positions; joined files: second file starts at column 20
d(i) = sqrt((column(i)-column(i+19))**2 + (column(i+1)-column(i+20))**2 + (column(i+2)-column(i+21))**2)
dmax(n) = (a = d(2), b = d(5), cc = d(8), (a > b ? (a > cc ? a : cc) : (b > cc ? b : cc)))
j(a, b) = sprintf('< paste %s/%s.dat %s/%s.dat | grep -v "#"', run, a, run, b)
do for [c in '3000 10000'] {
  set title 'c = '.c
  plot j('c'.c.'_1pn', 'N') u 1:(dmax(0)) w l lc rgb C1 t '|1PN - Newton|', \
       j('c'.c.'_2pn', 'c'.c.'_1pn') u 1:(dmax(0)) w l lc rgb C2 t '|2PN - 1PN|', \
       j('c'.c.'_3pn-pair', 'c'.c.'_2pn') u 1:(dmax(0)) w l lc rgb C3 t '|(2PN + two-body 3PN) - 2PN|', \
       j('c'.c.'_2pn', 'c'.c.'_2pn_tol21') u 1:(dmax(0)) w l lc rgb NEWT t 'numerical error of 2PN (tol 1e-24 vs 1e-21)'
}
# closest pair distance and energy error along the 2PN run
set yrange [1e-4:1e2]; set ylabel 'pair distances'
set title 'c = 3000, 2PN: pair distances'
plot run.'/c3000_2pn.steps' u 1:3 w l lc rgb C3 t 'r(3,4)', '' u 1:4 w l lc rgb C1 t 'r(3,5)', '' u 1:5 w l lc rgb C2 t 'r(4,5)'
set yrange [1e-32:1e0]; set ylabel '|E - E_0| / |E_0|'
set title 'energy of each model along its own solution, c = 3000'
plot run.'/N.steps' u 1:(abs($7)+1e-33) w l lc rgb NEWT t 'Newton', \
     run.'/c3000_1pn.steps' u 1:(abs($7)) w l lc rgb C1 t '1PN', \
     run.'/c3000_2pn.steps' u 1:(abs($7)) w l lc rgb C2 t '2PN', \
     run.'/c3000_3pn-pair.steps' u 1:(abs($7)) w l lc rgb C3 t '2PN + two-body 3PN'
unset multiplot
