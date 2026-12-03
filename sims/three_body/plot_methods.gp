# Work-precision diagram of the integrators (data: run_method_compare.sh).
#   gnuplot -e "run='run'" sims/three_body/plot_methods.gp
if (!exists("run")) run = 'run'
set terminal pngcairo size 1500,700 font 'DejaVu Sans,13' linewidth 1.4
set output 'sims/three_body/fig/pyth_methods.png'
set multiplot layout 1,2 title 'Newtonian Pythagorean problem to t = 20: error of the positions against right-hand-side evaluations'
set logscale xy; set format y '10^{%T}'; set format x '10^{%T}'
set xlabel 'right-hand-side evaluations'; set ylabel 'max position error at t = 20'
set grid lc rgb '#dddddd'; set key top right
set xtics ('10^3' 1e3, '10^4' 1e4, '10^5' 1e5, '10^6' 1e6, '10^7' 1e7)
names = 'gbs dop54 rkf78 dp87 verner98 feagin108 feagin1210 feagin1412'
titles = '"GBS extrapolation" "Dormand-Prince 5(4)" "Fehlberg 7(8)" "Dormand-Prince 8(7)" "Verner 9(8)" "Feagin 10(8)" "Feagin 12(10)" "Feagin 14(12)"'
colors = '#000000 #888888 #1f6fd0 #e8651a #2a9d55 #b0489c #c9a400 #d03030'
set title 'double precision'
set xrange [3e3:3e6]; set yrange [1e-10:1e2]
plot for [i=1:8] run.'/methods_f64.txt' index (i-1) u 3:6 w lp pt (i+3) lc rgb word(colors, i) t word(titles, i)
set title 'double-double (exact coefficients: GBS, Fehlberg 7(8) only)'
set xrange [5e3:3e7]; set yrange [1e-24:1e0]
plot for [i=1:8] run.'/methods_dd.txt' index (i-1) u 3:6 w lp pt (i+3) lc rgb word(colors, i) t word(titles, i)
unset multiplot
