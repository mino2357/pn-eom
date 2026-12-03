* Exact check of Lorentz-boost invariance (docs/fokker_3pn.md eq. (13.2)) of the G^2 m1 m2 m3 Lagrangian from g2tri.frm:
*   EL( delta_Gal L_hi + delta_1 L_lo ) . tau = 0      along an explicit world-line with rational jets.
*   python3 elcheck_rules.py K seed;  form -d NMAX=10 -d HI=6 -d K=4 elcheck.frm
* elrules_*.h replace all scalars by truncated series in t with perturbation parameters f (boost) and g0..gK
* (Euler-Lagrange variation of slot k); EL.tau = sum_k (-1)^k k! [t^k f g_k].
#-
Off Statistics;
Symbols ep,m1,m2,m3,r12,r13,r23,ir12,ir13,ir23,iS,lnS,lnS0,kap,t,f,g0,g1,g2,g3,g4,g5,g6,n;
Vectors v1,v2,v3,w1,w2,w3,j1,j2,j3,s1,s2,s3,z1,z2,z3,y12,y13,y23;
#define LO "{`HI'-2}"
Local LL =
#include g2tri_`NMAX'.out
;
.sort
Bracket ep;
.sort
Local LHI = LL[ep^`HI'];
#if `HI' > 2
Local LLO = LL[ep^{`HI'-2}];
#endif
.sort
Drop LL;
id m1 = 1; id m2 = 1; id m3 = 1;
id r12^n?neg_ = ir12^-n;
id r13^n?neg_ = ir13^-n;
id r23^n?neg_ = ir23^-n;
.sort
#procedure trunc
  if (count(t,1) > `K') discard;
  if (count(f,1) > 1) discard;
  if (count(g0,1,g1,1,g2,1,g3,1,g4,1,g5,1,g6,1) > 1) discard;
#endprocedure
Local GAL = LHI;
.sort
if (expression(LHI,GAL));
#include elrules_gal.h
endif;
#if `HI' > 2
if (expression(LLO));
#include elrules_d1.h
endif;
#endif
.sort
#if `HI' > 2
Local LAM = LHI + LLO;
#else
Local LAM = LHI;
#endif
.sort
* keep f^1 and one g; EL.tau = sum_k (-1)^k k! [t^k g_k f]
#do X={LAM,GAL}
  if (expression(`X'));
    if (count(f,1) != 1) discard;
    if (count(g0,1,g1,1,g2,1,g3,1,g4,1,g5,1,g6,1) != 1) discard;
    id f = 1;
    #do k=0,`K'
      if (count(g`k',1) == 1);
        if (count(t,1) != `k') discard;
        id t = 1;
        id g`k' = (-1)^`k'*fac_(`k');
      endif;
    #enddo
    if (count(g0,1,g1,1,g2,1,g3,1,g4,1,g5,1,g6,1) != 0) discard;
    if (count(t,1) != 0) discard;
  endif;
#enddo
.sort
Drop LHI;
#if `HI' > 2
Drop LLO;
#endif
Bracket lnS0,kap;
Print LAM,GAL;
.end
