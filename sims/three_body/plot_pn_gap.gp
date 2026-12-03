# The irregular gap between the mass-3 and mass-4 branches (x_3 = 1, y_3 = 3.324 .. 3.344, step 5e-5), Newton and 1PN.
#   gnuplot sims/three_body/plot_pn_gap.gp     (data: run/pn/gap_*.txt.parts from scan1d.sh)
if (!exists("out")) out = 'sims/three_body/fig/pyth_pn_gap.png'
C3 = '#2a9d55'; C4 = '#1f6fd0'; C5 = '#e8651a'; NONE = '#999999'
set terminal pngcairo size 1600,1300 font 'DejaVu Sans,13' linewidth 1.2
set output out
set multiplot layout 3,1 title 'Between the mass-3 and mass-4 branches (x_3 = 1), step 5e-5: Newton and 1PN (t <= 100)'
set grid lc rgb '#dddddd'; set xrange [3.3238:3.3442]; set yrange [-0.4:6.5]; set ylabel 'asymptotic speed'
src(n) = sprintf('< cat run/pn/%s.txt.parts/p_* 2>/dev/null | sort -g', n)
array N[3] = ['gap_N', 'gap_1pn_c10000', 'gap_1pn_c3000']
array T[3] = ['Newton', '1PN, c = 10000', '1PN, c = 3000']
do for [k=1:3] {
  set title T[k]
  if (k == 3) { set xlabel 'initial y of mass 3' } else { unset xlabel }
  if (k == 1) { set key top right horizontal } else { unset key }
  f = src(N[k])
  plot f u ($2==3?$1:1/0):3 w p pt 7 ps 0.6 lc rgb C3 t 'mass 3 escapes', \
       f u ($2==4?$1:1/0):3 w p pt 7 ps 0.6 lc rgb C4 t 'mass 4', \
       f u ($2==5?$1:1/0):3 w p pt 7 ps 0.6 lc rgb C5 t 'mass 5', \
       f u ($2==0?$1:1/0):(-0.2) w p pt 2 ps 0.6 lc rgb NONE t 'none'
}
unset multiplot
