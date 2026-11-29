# Least-squares quadratic fit v^2 = a + b (y - y0) + c (y - y0)^2 and its root nearest y0.  Input lines: y v_inf.
{ n++; X[n]=$1; V[n]=$2*$2 }
END {
  y0 = X[1]; for (i=1;i<=n;i++) { x=X[i]-y0; s0++; s1+=x; s2+=x*x; s3+=x^3; s4+=x^4; t0+=V[i]; t1+=V[i]*x; t2+=V[i]*x*x }
  # normal equations (3x3) by Cramer's rule
  D  = s0*(s2*s4-s3*s3) - s1*(s1*s4-s3*s2) + s2*(s1*s3-s2*s2)
  A  = (t0*(s2*s4-s3*s3) - s1*(t1*s4-s3*t2) + s2*(t1*s3-s2*t2)) / D
  B  = (s0*(t1*s4-t2*s3) - t0*(s1*s4-s3*s2) + s2*(s1*t2-t1*s2)) / D
  C  = (s0*(s2*t2-s3*t1) - s1*(s1*t2-t1*s2) + t0*(s1*s3-s2*s2)) / D
  disc = B*B - 4*A*C; r = (-B + sqrt(disc)) / (2*C); if (C == 0) r = -A/B
  # pick the root closer to the data
  r2 = (-B - sqrt(disc)) / (2*C); if ((r2 > r ? r2 - r : r - r2) > 0 && (r2 < 0 ? -r2 : r2) < (r < 0 ? -r : r)) r = r2
  printf "%.9f %.3f %.1f %d\n", y0 + r, B, C, n
}
