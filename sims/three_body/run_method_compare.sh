#!/bin/sh
# Work-precision comparison of the integrators on the Newtonian Pythagorean problem up to t = 20 (past the closest
# encounter at t = 15.83).  Reference: a 60-digit run (GBS, tol 1e-50).
#   sh sims/three_body/run_method_compare.sh [run]        -> run/methods_f64.txt, run/methods_dd.txt
RUN=${1:-run}
P=./target/release/pyth
[ -f $RUN/N_mp60.dat ] || $P --model N --type mp --digits 60 --tol 1e-50 --tend 20 --out $RUN/N_mp60 > /dev/null
for ty in f64 dd; do
  out=$RUN/methods_$ty.txt
  echo "# method tol rhs_evaluations steps rejected max_position_error wall_seconds" > $out
  for me in gbs dop54 rkf78 dp87 verner98 feagin108 feagin1210 feagin1412; do
    if [ $ty = f64 ]; then tols="1e-6 1e-8 1e-10 1e-12 1e-14"; else tols="1e-8 1e-12 1e-16 1e-20 1e-24 1e-28"; fi
    if [ $ty = dd ]; then
      case $me in
        dop54) tols="1e-8 1e-12 1e-16" ;;
        # tables that satisfy the order conditions only to 1e-16 .. 1e-18: below that the error estimate cannot
        # decrease and the step size collapses (dp87 at tol 1e-24 needs 2e8 evaluations)
        dp87|verner98|feagin108|feagin1210|feagin1412) tols="1e-8 1e-12 1e-16 1e-20" ;;
      esac
    fi
    for tol in $tols; do
      $P --model N --type $ty --method $me --tol $tol --tend 20 --dt-out 20 --ref $RUN/N_mp60.dat | awk -v me=$me -v tol=$tol '
        /rhs evaluations/ {st=$5; rj=$7; sub(/\)/,"",rj); ev=$10; w=$13}
        /difference from/ {e=$5; sub(/,/,"",e)}
        END {print me, tol, ev, st, rj, e, w}' >> $out
    done
    echo >> $out; echo >> $out
  done
done
