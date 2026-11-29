# Successive magnifications of the outcome diagram of the Newtonian Pythagorean problem (t <= 100) in the initial y
# of mass 3 (data: scan_y3.sh, levels L1 .. L5; see docs/pyth_perturb.md).   gnuplot sims/three_body/plot_pyth_y3_zoom.gp
if (!exists("run")) run = 'run/scan'
C3 = '#2a9d55'; C4 = '#1f6fd0'; C5 = '#e8651a'; NONE = '#999999'
set terminal pngcairo size 1800,1700 font 'DejaVu Sans,13' linewidth 1.2
set output 'sims/three_body/fig/pyth_y3_zoom.png'
set multiplot layout 3,2 title 'Newtonian Pythagorean problem, t <= 100: which body escapes and its asymptotic speed, under successive magnification of the initial y of mass 3'
set grid lc rgb '#dddddd'; set yrange [-0.4:6.5]; set ylabel 'asymptotic speed of the escaper'
array Y0[5] = [2.980, 2.9800, 2.98010, 2.980100, 2.9801004]
array SC[5] = [1e3, 1e4, 1e5, 1e6, 1e7]
array EX[5] = [3, 4, 5, 6, 7]
array ST[5] = ['5e-6', '5e-7', '5e-8', '5e-9', '5e-10']
do for [l=1:5] {
  f = sprintf('%s/L%d/scan.txt', run, l)
  set title sprintf('step %s:  y_3(0) from %.7f to %.7f', ST[l], Y0[l], Y0[l] + 2.0/SC[l])
  set xlabel sprintf('(y_3(0) - %.7f) x 10^%d', Y0[l], EX[l]); set xrange [-0.02:2.02]
  if (l == 1) { set key top right horizontal } else { unset key }
  plot f u ($17==3?($2-Y0[l])*SC[l]:1/0):19 w p pt 7 ps 0.6 lc rgb C3 t 'mass 3 escapes', \
       f u ($17==4?($2-Y0[l])*SC[l]:1/0):19 w p pt 7 ps 0.6 lc rgb C4 t 'mass 4', \
       f u ($17==5?($2-Y0[l])*SC[l]:1/0):19 w p pt 7 ps 0.6 lc rgb C5 t 'mass 5', \
       f u ($17==0?($2-Y0[l])*SC[l]:1/0):(-0.2) w p pt 2 ps 0.6 lc rgb NONE t 'no escape by t = 100'
}
f = run.'/L5/scan.txt'
set title 'step 5e-10: direction of motion of the escaper'; set yrange [-180:180]; set ytics 90; set ylabel 'direction (degrees)'
plot f u ($17==3?($2-Y0[5])*SC[5]:1/0):20 w p pt 7 ps 0.6 lc rgb C3, f u ($17==4?($2-Y0[5])*SC[5]:1/0):20 w p pt 7 ps 0.6 lc rgb C4, \
     f u ($17==5?($2-Y0[5])*SC[5]:1/0):20 w p pt 7 ps 0.6 lc rgb C5
unset multiplot
