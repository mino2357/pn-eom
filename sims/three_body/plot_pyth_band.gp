# The wide band of prompt escapes of the Newtonian Pythagorean problem (x_3 = 1, y_3 = 3.20 .. 3.42) and its edges
# (data: scan_y3.sh; see docs/pyth_candidates.md).     gnuplot sims/three_body/plot_pyth_band.gp
if (!exists("run")) run = 'run/scan'
C3 = '#2a9d55'; C4 = '#1f6fd0'; C5 = '#e8651a'; NONE = '#999999'
set terminal pngcairo size 1800,1250 font 'DejaVu Sans,13' linewidth 1.2
set output 'sims/three_body/fig/pyth_band.png'
set multiplot layout 2,2 title 'Newtonian Pythagorean problem, t <= 100: the band of prompt escapes in the initial y of mass 3 (x_3 = 1)'
set grid lc rgb '#dddddd'
pl(f, x0, sc) = sprintf("'%s' u ($17==3?($2-%.6f)*%g:1/0):19 w p pt 7 ps 0.6 lc rgb C3 t 'mass 3 escapes', '%s' u ($17==4?($2-%.6f)*%g:1/0):19 w p pt 7 ps 0.6 lc rgb C4 t 'mass 4', '%s' u ($17==5?($2-%.6f)*%g:1/0):19 w p pt 7 ps 0.6 lc rgb C5 t 'mass 5', '%s' u ($17==0?($2-%.6f)*%g:1/0):(-0.2) w p pt 2 ps 0.6 lc rgb NONE t 'none by t = 100'", f, x0, sc, f, x0, sc, f, x0, sc, f, x0, sc)
set ylabel 'asymptotic speed of the escaper'; set yrange [-0.4:6.5]
set title 'whole band, step 5e-4'; set xlabel 'initial y of mass 3'; set xrange [3.198:3.422]; set key top left
eval 'plot '.pl(run.'/A0/scan.txt', 0.0, 1.0)
set title 'lower edge: the escape energy passes through zero (step 5e-6)'
set xlabel '(y_3(0) - 3.2649) x 10^4'; set xrange [-11:9.5]; set ylabel '(asymptotic speed)^2'; set yrange [-0.01:0.1]; set key top left
f1 = run.'/A_T1/scan.txt'
plot f1 u ($17==3?($2-3.2649)*1e4:1/0):($19**2) w p pt 7 ps 0.6 lc rgb C3 t 'mass 3 escapes', \
     f1 u ($17==0?($2-3.2649)*1e4:1/0):(0) w p pt 2 ps 0.6 lc rgb NONE t 'none by t = 100', \
     (x > 0.2915 ? 108.2*(x*1e-4 - 0.2915e-4) : 1/0) w l lc rgb '#000000' dt 2 t '108.2 (y_3 - 3.2649292)'
set ylabel 'asymptotic speed of the escaper'; set yrange [-0.4:6.5]; set key top right
set title 'between the mass-3 and mass-5 branches (step 5e-6)'; set xlabel '(y_3(0) - 3.3236) x 10^3'; set xrange [-0.02:2.02]
eval 'plot '.pl(run.'/A_T2/scan.txt', 3.3236, 1e3)
set title 'upper end of the mass-5 branch (step 5e-6)'; set xlabel '(y_3(0) - 3.3362) x 10^3'
eval 'plot '.pl(run.'/A_T3/scan.txt', 3.3362, 1e3)
unset multiplot
