#!/bin/sh
# Newtonian Pythagorean problem: scan of the initial y coordinate of mass 3 (double-double, GBS, tolerance 1e-24).
#   sh sims/three_body/scan_y3.sh OUTDIR TEND "list of dy values"
# One line per run in OUTDIR/scan.txt:
#   1 dy  2 y3(0)  3 q45  4 hz45  5 t45  6 vmax  7-12 x3 y3 x4 y4 x5 y5 at TEND  13 max|dE/E|
#   14 escaping mass (3, 4, 5; 0 = none)  15 time at which it is farther than 20 from both others
#   16 direction of the escaper seen from the centre of mass of the other two at TEND (degrees)
#   17 escaping mass by the energy criterion at TEND (0 = none): the body recedes from the centre of mass of the other
#      two on a hyperbolic relative orbit (energy > 0, radial velocity > 0, distance > 10), the other two are bound,
#      and their separation is less than a third of that distance (without the last condition a far-away escaper makes
#      the remaining pair look unbound from the point of view of another assignment at some orbital phases)
#   18 its distance  19 its asymptotic speed sqrt(2 E_rel / mu)  20 its direction of motion (degrees)
#   21 semi-major axis of the remaining binary
# Optional 4th argument: tolerance (default 1e-24).
# q45, hz45, t45: osculating periapsis distance, angular momentum and time of the closest step of masses 4 and 5.
OUT=$1; TEND=$2; LIST=$3; TOL=${4:-1e-24}
mkdir -p $OUT
cat > $OUT/one.sh <<'EOS'
#!/bin/sh
OUT=$1; TEND=$2; d=$3; TOL=$4
./target/release/pyth --model N --type dd --tol $TOL --tend $TEND --dt-out $TEND --dy 1:$d --out $OUT/tmp_$d > $OUT/tmp_$d.log
esc=$(awk 'NR>2 { if ($3>20 && $4>20) {print 3, $1; f=1; exit} if ($3>20 && $5>20) {print 4, $1; f=1; exit} if ($4>20 && $5>20) {print 5, $1; f=1; exit} } END {if (!f) print 0, 0}' $OUT/tmp_$d.steps)
awk -v d=$d -v esc="$esc" '
  /osculating orbit of masses 4 and 5/ {t=$14; sub(/,/,"",t); q=$21; sub(/,/,"",q); h=$24}
  /largest speed/ {v=$3}
  /max \|E/ {e=$6}
  /final state/ {x3=$3; y3=$4; x4=$6; y4=$7; x5=$9; y5=$10
                 for (b=0; b<3; b++) { X[b]=$(3+3*b); Y[b]=$(4+3*b); U[b]=$(12+3*b); V[b]=$(13+3*b) } }
  END { split(esc, s, " "); ang=0
        if (s[1]==3) ang=atan2(y3-(4*y4+5*y5)/9, x3-(4*x4+5*x5)/9)
        if (s[1]==4) ang=atan2(y4-(3*y3+5*y5)/8, x4-(3*x3+5*x5)/8)
        if (s[1]==5) ang=atan2(y5-(3*y3+4*y4)/7, x5-(3*x3+4*x4)/7)
        M[0]=3; M[1]=4; M[2]=5; ee=0; eR=0; ev=0; ea=0; eb=0
        for (i=0; i<3; i++) { j=(i+1)%3; k=(i+2)%3; mb=M[j]+M[k]
          rx=X[i]-(M[j]*X[j]+M[k]*X[k])/mb; ry=Y[i]-(M[j]*Y[j]+M[k]*Y[k])/mb
          vx=U[i]-(M[j]*U[j]+M[k]*U[k])/mb; vy=V[i]-(M[j]*V[j]+M[k]*V[k])/mb
          R=sqrt(rx*rx+ry*ry); erel=0.5*(vx*vx+vy*vy)-(M[i]+mb)/R
          bx=X[j]-X[k]; by=Y[j]-Y[k]; bu=U[j]-U[k]; bv=V[j]-V[k]
          eb_=0.5*(bu*bu+bv*bv)-mb/sqrt(bx*bx+by*by)
          if (erel>0 && rx*vx+ry*vy>0 && R>10 && eb_<0 && sqrt(bx*bx+by*by)<R/3) { ee=M[i]; eR=R; ev=sqrt(2*erel); ea=atan2(vy,vx)*57.29577951308232; eb=-mb/(2*eb_) } }
        printf "%s %.12f %s %s %s %s %.12e %.12e %.12e %.12e %.12e %.12e %s %s %s %.6f %d %.6f %.8f %.6f %.8f\n", d, 3+d, q, h, t, v, x3, y3, x4, y4, x5, y5, e, s[1], s[2], ang*57.29577951308232, ee, eR, ev, ea, eb}' $OUT/tmp_$d.log > $OUT/r_$d.txt
rm -f $OUT/tmp_$d.dat $OUT/tmp_$d.orb $OUT/tmp_$d.steps $OUT/tmp_$d.log
EOS
echo $LIST | tr ' ' '\n' | grep . | xargs -P 8 -I{} sh $OUT/one.sh $OUT $TEND {} $TOL
cat $OUT/r_*.txt | sort -g -k2 > $OUT/scan.txt
rm -f $OUT/r_*.txt $OUT/one.sh
