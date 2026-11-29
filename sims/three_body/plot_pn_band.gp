# The band of prompt escapes (x_3 = 1) for Newton, 1PN and 2PN (data: scan1d.sh; docs/pyth_pn_chaos.md).
#   gnuplot sims/three_body/plot_pn_band.gp      (reads run/pn/*.parts, so it also works while the scans run)
if (!exists("out")) out = 'sims/three_body/fig/pyth_pn_band.png'
C3 = '#2a9d55'; C4 = '#1f6fd0'; C5 = '#e8651a'; NONE = '#999999'
set terminal pngcairo size 1600,1700 font 'DejaVu Sans,13' linewidth 1.2
set output out
set multiplot layout 4,1 title 'Pythagorean problem, x_3 = 1: which body escapes and its asymptotic speed, Newton / 1PN / 2PN (double-double, GBS, tol 1e-22)'
set grid lc rgb '#dddddd'; set xrange [3.198:3.422]; set yrange [-0.4:6.5]; set ylabel 'asymptotic speed'
src(n) = sprintf('< cat run/pn/%s.txt.parts/p_* 2>/dev/null | sort -g', n)
array N[4] = ['band_N', 'band_1pn_c10000', 'band_1pn_c3000', 'band_2pn_c3000']
array T[4] = ['Newton (t <= 100)', '1PN, c = 10000 (t <= 100)', '1PN, c = 3000 (t <= 100)', '2PN, c = 3000 (t <= 40; y_3 = 3.26 .. 3.37 only)']
do for [k=1:4] {
  set title T[k]
  if (k == 4) { set xlabel 'initial y of mass 3' } else { unset xlabel }
  if (k == 1) { set key top left horizontal } else { unset key }
  f = src(N[k])
  plot f u ($2==3?$1:1/0):3 w p pt 7 ps 0.6 lc rgb C3 t 'mass 3 escapes', \
       f u ($2==4?$1:1/0):3 w p pt 7 ps 0.6 lc rgb C4 t 'mass 4', \
       f u ($2==5?$1:1/0):3 w p pt 7 ps 0.6 lc rgb C5 t 'mass 5', \
       f u ($2==0?$1:1/0):(-0.2) w p pt 2 ps 0.6 lc rgb NONE t 'none'
}
unset multiplot
