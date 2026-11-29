# Shift of the escape threshold (lower edge of the mass-3 branch, x_3 = 1) with c.   Data: threshold_table.sh
set terminal pngcairo size 1500,650 font 'DejaVu Sans,13' linewidth 1.4
set output 'sims/three_body/fig/pyth_pn_threshold.png'
f = 'run/pn/threshold_table.txt'
set multiplot layout 1,2 title 'Bifurcation point (mass 3 escapes / returns) moves with the speed of light c: x_3 = 1, Pythagorean masses'
set grid lc rgb '#dddddd'
set logscale xy; set format y '10^{%T}'; set xlabel 'c'; set ylabel 'shift of the threshold y_3^* from Newton'
set xrange [1200:50000]; set key top right; set xtics ('1500' 1500, '3000' 3000, '5000' 5000, '10000' 10000, '20000' 20000, '40000' 40000)
set title 'shift against c (dashed: 11354 / c^2)'
plot f u (strcol(1) eq '1pn' ? $2 : 1/0):4 w p pt 7 ps 1.6 lc rgb '#1f6fd0' t '1PN', \
     f u (strcol(1) eq '2pn' ? $2 : 1/0):4 w p pt 6 ps 2.4 lc rgb '#e8651a' t '2PN', \
     11354/x**2 w l dt 2 lc rgb '#333333' t '11354 / c^2'
unset logscale; set format y '%g'; set format x '%g'; set xtics auto; set xlabel '10^7 / c^2'; set ylabel 'c^2 x shift'; set autoscale; set xrange [-0.1:4.8]; set yrange [11290:11480]
# error bars: resolution of the threshold location, about 6e-8 in y_3 (see docs/pyth_pn_chaos.md)
err(c) = 6e-8 * c**2
set title 'c^2 x shift: constant at leading order, the slope is the 1/c^4 term'; set key bottom right
plot f u (strcol(1) eq '1pn' ? 1e7/$2**2 : 1/0):5:(err($2)) w yerrorbars pt 7 ps 1.6 lc rgb '#1f6fd0' t '1PN', \
     f u (strcol(1) eq '2pn' ? 1e7/$2**2 : 1/0):5:(err($2)) w yerrorbars pt 6 ps 2.4 lc rgb '#e8651a' t '2PN', \
     11354 + 2.4e8 * x * 1e-7 w l dt 2 lc rgb '#333333' t '11354 + 2.4x10^8 / c^2'
unset multiplot
