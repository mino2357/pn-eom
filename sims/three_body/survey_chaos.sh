#!/bin/sh
# Survey of other three-body configurations with the same tools (Newton, double-double, GBS, tolerance 1e-24).
# For each configuration: closest approaches, which body escapes, and the amplification of an initial displacement of
# 1e-20 (y coordinate of body 0) at ten times up to T.     sh sims/three_body/survey_chaos.sh > run/survey/survey.txt
P=./target/release/pyth
OUT=run/survey; mkdir -p $OUT
one() {  # name T masses y0 v0
  name=$1; T=$2; M=$3; Y=$4; V=$5
  dt=$(awk -v T=$T 'BEGIN{print T/10}')
  $P --model N --type dd --tol 1e-24 --tend $T --dt-out $dt --m $M --y0 $Y --v0 $V --out $OUT/$name > $OUT/$name.log
  echo "== $name  masses $M  T = $T"
  grep "rhs evaluations\|max |E\|closest approach\|largest speed" $OUT/$name.log | cut -c1-120
  # escape by the energy criterion at T
  awk -v M="$M" '/final state/ { split(M, m, ","); for (b=0;b<3;b++){X[b]=$(3+3*b);Y[b]=$(4+3*b);U[b]=$(12+3*b);W[b]=$(13+3*b)}
     r="none"; for (i=0;i<3;i++){j=(i+1)%3;k=(i+2)%3; mb=m[j+1]+m[k+1]
       rx=X[i]-(m[j+1]*X[j]+m[k+1]*X[k])/mb; ry=Y[i]-(m[j+1]*Y[j]+m[k+1]*Y[k])/mb; vx=U[i]-(m[j+1]*U[j]+m[k+1]*U[k])/mb; vy=W[i]-(m[j+1]*W[j]+m[k+1]*W[k])/mb
       R=sqrt(rx*rx+ry*ry); e=0.5*(vx*vx+vy*vy)-(m[i+1]+mb)/R; bx=X[j]-X[k]; by=Y[j]-Y[k]; bu=U[j]-U[k]; bw=W[j]-W[k]; eb=0.5*(bu*bu+bw*bw)-mb/sqrt(bx*bx+by*by)
       if (e>0 && rx*vx+ry*vy>0 && eb<0 && sqrt(bx*bx+by*by)<R/3) r=sprintf("body %d (mass %s) escapes: distance %.1f, v_inf %.3f, binary semi-major axis %.3f", i, m[i+1], R, sqrt(2*e), -mb/(2*eb)) }
     print "  outcome at T: " r }' $OUT/$name.log
  printf "  amplification of a 1e-20 displacement at t = T/10 .. T:"
  for k in 1 2 3 4 5 6 7 8 9 10; do
    t=$(awk -v T=$T -v k=$k 'BEGIN{print T*k/10}')
    echo "$t $name"
  done | xargs -P 8 -L 1 sh -c 'd=$(./target/release/pyth --model N --type dd --tol 1e-24 --tend $0 --dt-out $0 --m '$M' --y0 '$Y' --v0 '$V' --dy 1:1e-20 --ref '$OUT'/$1.dat | awk "/difference from/ {x=\$5; sub(/,/,\"\",x); print x}"); echo "$0 $d"' | sort -g | awk '{printf " %.1e", $2/1e-20} END{print ""}'
}
Z=0,0,0,0,0,0,0,0,0
one pyth_3_4_5        100 3,4,5     1,3,0,-2,-1,0,1,-1,0  $Z
one swapped_5_4_3     100 5,4,3     1,3,0,-2,-1,0,1,-1,0  $Z
one equal_on_3_4_5    100 4,4,4     1,3,0,-2,-1,0,1,-1,0  $Z
one pyth_5_12_13      300 5,12,13   12,0,0,0,5,0,0,0,0    $Z
one pyth_8_15_17      350 8,15,17   15,0,0,0,8,0,0,0,0    $Z
one isosceles_equal   100 4,4,4     0,3,0,-2,-1,0,2,-1,0  $Z
# figure-eight choreography (Chenciner & Montgomery 2000; initial data of Simo), period 6.3259
F8Y=0.97000436,-0.24308753,0,-0.97000436,0.24308753,0,0,0,0
one figure_eight      100 1,1,1 $F8Y 0.466203685,0.43236573,0,0.466203685,0.43236573,0,-0.93240737,-0.86473146,0
one figure_eight_v5pc 100 1,1,1 $F8Y 0.466203685,0.43236573,0,0.466203685,0.43236573,0,-0.97902774,-0.86473146,0
