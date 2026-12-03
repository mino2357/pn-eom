#!/bin/sh
# Location of the escape threshold at the lower edge of the mass-3 branch (x_3 = 1) for a model and a value of c.
#   sh sims/three_body/threshold.sh OUTDIR MODEL C GUESS
# Five runs at y3 = GUESS + k * 1e-4 (k = 1..5), then a linear fit of v_inf^2 against y3 gives the root y3*.
# Appends "MODEL C y3* slope n_points max_fit_residual" to OUTDIR/threshold.txt.
OUT=$1; MODEL=$2; C=$3; G=$4
D=$OUT/th_${MODEL}_$C
L=$(awk -v g=$G 'BEGIN{for(k=1;k<=5;k++) printf "%.8f ", g+k*1e-4}')
sh sims/three_body/scan1d.sh $D.txt $MODEL $C 150 1e-22 1 "$L"
awk -v m=$MODEL -v c=$C '$2==3 && $3>0 {n++; x[n]=$1; y[n]=$3*$3; sx+=$1; sy+=$3*$3; sxx+=$1*$1; sxy+=$1*$3*$3}
  END { if (n < 3) { printf "%s %s nan nan %d nan\n", m, c, n; exit }
        b=(n*sxy-sx*sy)/(n*sxx-sx*sx); a=(sy-b*sx)/n; r=0
        for (i=1;i<=n;i++) { d=y[i]-(a+b*x[i]); if (d<0) d=-d; if (d>r) r=d }
        printf "%s %s %.9f %.4f %d %.2e\n", m, c, -a/b, b, n, r }' $D.txt >> $OUT/threshold.txt
