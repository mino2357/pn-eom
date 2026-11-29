#!/bin/sh
# Escape map of the Newtonian Pythagorean problem in the initial position (x, y) of mass 3 (t <= TEND).
#   sh sims/three_body/map_xy3.sh OUT X0 X1 Y0 Y1 N [TEND]      -> OUT (rows: x y escaper v_inf vmax max|dE|; blank line per row of the grid)
# escaper: 3, 4, 5 by the energy criterion at TEND, 0 = none, -1 = the run failed (collision)
OUT=$1; X0=$2; X1=$3; Y0=$4; Y1=$5; N=$6; T=${7:-100}
TMP=$OUT.parts; mkdir -p $TMP
awk -v x0=$X0 -v x1=$X1 -v y0=$Y0 -v y1=$Y1 -v n=$N 'BEGIN{for(i=0;i<=n;i++)for(j=0;j<=n;j++) printf "%d %d %.6f %.6f\n", i, j, x0+(x1-x0)*i/n, y0+(y1-y0)*j/n}' |
xargs -P 8 -L 1 sh -c './target/release/pyth --model N --type dd --tol 1e-22 --tend '$T' --dt-out '$T' --y0 $2,$3,0,-2,-1,0,1,-1,0 2>/dev/null | awk -v i=$0 -v j=$1 -v x=$2 -v y=$3 "
  /largest speed/ {v=\$3} /max \\|E/ {e=\$6}
  /final state/ { m[0]=3;m[1]=4;m[2]=5; for(b=0;b<3;b++){X[b]=\$(3+3*b);Y[b]=\$(4+3*b);U[b]=\$(12+3*b);W[b]=\$(13+3*b)}
    for(a=0;a<3;a++){p=(a+1)%3;q=(a+2)%3; mb=m[p]+m[q]; rx=X[a]-(m[p]*X[p]+m[q]*X[q])/mb; ry=Y[a]-(m[p]*Y[p]+m[q]*Y[q])/mb
      vx=U[a]-(m[p]*U[p]+m[q]*U[q])/mb; vy=W[a]-(m[p]*W[p]+m[q]*W[q])/mb; R=sqrt(rx*rx+ry*ry); en=0.5*(vx*vx+vy*vy)-12/R
      bx=X[p]-X[q]; by=Y[p]-Y[q]; bu=U[p]-U[q]; bw=W[p]-W[q]; eb=0.5*(bu*bu+bw*bw)-mb/sqrt(bx*bx+by*by)
      if(en>0 && rx*vx+ry*vy>0 && R>10 && eb<0 && sqrt(bx*bx+by*by)<R/3){es=m[a]; vi=sqrt(2*en)} } ok=1 }
  END { if(!ok){es=-1} printf \"%s %s %d %.5f %s %s\\n\", x, y, es+0, vi+0, v+0, e+0 > \"'$TMP'/p_\" i \"_\" j }"'
for i in $(seq 0 $N); do for j in $(seq 0 $N); do cat $TMP/p_${i}_$j 2>/dev/null; done; echo; done > $OUT
rm -rf $TMP
