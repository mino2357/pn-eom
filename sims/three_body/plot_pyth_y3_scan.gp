# Outcome of the Newtonian Pythagorean problem as a function of the initial y coordinate of mass 3
# (data: scan_y3.sh; see docs/pyth_perturb.md).     gnuplot sims/three_body/plot_pyth_y3_scan.gp
if (!exists("run")) run = 'run/scan'
C3 = '#2a9d55'; C4 = '#1f6fd0'; C5 = '#e8651a'; NONE = '#999999'
set terminal pngcairo size 1800,1500 font 'DejaVu Sans,13' linewidth 1.2
set output 'sims/three_body/fig/pyth_y3_scan.png'
set multiplot layout 3,2 title 'Newtonian Pythagorean problem: dependence on the initial y of mass 3 (double-double, GBS, tolerance 1e-24)'
set grid lc rgb '#dddddd'
ystar = 2.9777445
do for [row=1:3] {
  do for [col=1:2] {
    f100 = (col == 1) ? run.'/w100/scan.txt' : run.'/z100/scan.txt'
    f20 = (col == 1) ? run.'/w20/scan.txt' : run.'/z20/scan.txt'
    if (col == 1) { set xrange [2.899:3.001]; set xtics 0.02 } else { set xrange [2.9698:2.9902]; set xtics 0.005 }
    set xlabel 'initial y of mass 3'
    set arrow 1 from ystar, graph 0 to ystar, graph 1 nohead lc rgb '#bb0000' dt 2
    if (row == 1) {
      unset logscale y; set format y '%g'; set yrange [0:110]; set ylabel 'escape time'; set key bottom right horizontal
      set title (col == 1 ? 'which body escapes, and when (t <= 100); step 0.0005' : 'the same, step 0.00005')
      plot f100 u ($14==3?$2:1/0):15 w p pt 7 ps 0.7 lc rgb C3 t 'mass 3', \
           f100 u ($14==4?$2:1/0):15 w p pt 7 ps 0.7 lc rgb C4 t 'mass 4', \
           f100 u ($14==5?$2:1/0):15 w p pt 7 ps 0.7 lc rgb C5 t 'mass 5', \
           f100 u ($14==0?$2:1/0):(105) w p pt 2 ps 0.7 lc rgb NONE t 'none by t = 100'
    }
    if (row == 2) {
      set yrange [-180:180]; set ytics 90; set ylabel 'direction of the escaper (degrees)'; unset key
      set title 'direction of the escaping body at t = 100'
      plot f100 u ($14==3?$2:1/0):16 w p pt 7 ps 0.7 lc rgb C3, f100 u ($14==4?$2:1/0):16 w p pt 7 ps 0.7 lc rgb C4, \
           f100 u ($14==5?$2:1/0):16 w p pt 7 ps 0.7 lc rgb C5
      set ytics auto
    }
    if (row == 3) {
      set logscale y; set format y '10^{%T}'; set yrange [1e-9:1e-1]; set ylabel 'periapsis distance q'; set key bottom left
      set title 'masses 4 and 5 at their closest step (t <= 20): osculating periapsis; colour = sign of h'
      plot f20 u ($4>0?$2:1/0):3 w p pt 7 ps 0.6 lc rgb '#000000' t 'h > 0', f20 u ($4<0?$2:1/0):3 w p pt 7 ps 0.6 lc rgb '#bb0000' t 'h < 0'
    }
  }
}
unset multiplot
