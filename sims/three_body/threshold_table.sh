#!/bin/sh
# Table of escape thresholds (quadratic fit of v_inf^2, see threshold.sh, quadroot.awk) relative to Newton.
#   sh sims/three_body/threshold_table.sh run/pn > run/pn/threshold_table.txt
# columns: model c y* shift_from_Newton c^2*shift
O=$1
q() { awk '$2==3 {print $1, $3}' $O/th_$1.txt | awk -f sims/three_body/quadroot.awk | cut -d' ' -f1; }
YN=$(q N_0)
echo "# model c y_star shift c2_shift   (Newton y_star = $YN)"
for f in $O/th_1pn_*.txt $O/th_2pn_*.txt; do
  b=${f##*/th_}; b=${b%.txt}; m=${b%_*}; c=${b#*_}
  [ -s $f ] || continue
  y=$(q $b); [ -n "$y" ] && awk -v m=$m -v c=$c -v y=$y -v yn=$YN 'BEGIN{d=y-yn; printf "%s %d %.9f %.6e %.2f\n", m, c, y, d, c*c*d}'
done | sort -k1,1 -k2,2n
