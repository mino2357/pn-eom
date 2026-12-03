* G^2 three-body sector (m1 m2 m3) of the harmonic-gauge Fokker Lagrangian, order by order in eps = 1/c.
*
*   L|_{G^2, m1 m2 m3} = (c^4/(32 pi G)) int d^3x calL_3[h1] + sum_A (quadratic part of L_A in h1 at y_A)
*
* h1 = h_1 + h_2 + h_3 (linear, time-symmetric fields, docs/fokker_3pn.md eq. (8.6)); calL_3 is eq. (8.8) with c_d = 1/2.
* All Lorentz indices are contravariant; every contraction is an eta-contraction, i.e. a FORM dot product with
*   n0.n0 = -1, n0.(spatial vector) = 0     (n0 = (1,0,0,0)).
* The 4-velocity is u_P = n0/eps + v_P.  d^rho = -eps n0^rho d_t - D_P^rho on the field of particle P, where D_P is
* the gradient with respect to y_P (d_x r_P = -d_{y_P} r_P).  d_t acts on the jets of P and on r_P (as v_P.D_P); since
* the three legs belong to different particles it can be applied to the whole term (counter symbols N1, N2, N3).
* Vertex: the three legs give int d^3x r_1^p1 r_2^p2 r_3^p3 = T(p1,p2,p3) = -4 pi UU(p1,p2,p3) (closed forms in
* tri3pt.h, from tri3pt.py), the gradients D_P are applied to UU afterwards.
* Contact terms: the fields of B and C at y_A give r_AB^p r_AC^q, the gradients act on them.
* G = 1; overall factor m1 m2 m3.  Jets: v (velocity), w (acceleration), j (da/dt), s (d^2a/dt^2), z (d^3a/dt^3).
*
*   form -d NMAX=10 g2tri.frm      (NMAX = 6, 8, 10 for 1PN, 2PN, 3PN)    output: g2tri_NMAX.out
#-
#ifndef `NMAX'
#define NMAX "6"
#endif
#if `NMAX'==6
  #define LMAX "2"
#elseif `NMAX'==8
  #define LMAX "4"
#else
  #define LMAX "6"
#endif
Off Statistics;
Symbols ep,e,n,n1,n2,n3,m1,m2,m3,N1,N2,N3,MK1,MK2,MK3,r12,r13,r23,iS,lnS,kap,cd;
Vectors X,Y,n0,v1,v2,v3,w1,w2,w3,j1,j2,j3,s1,s2,s3,z1,z2,z3,D1,D2,D3,y12,y13,y23,DV,q1,q2,q3,u;
Indices i1,i2,i3,i4,i5,i6,i7,i8;
CFunctions HF,DF,R1,R2,R3,UU,DIR1,DIR2,DIR3,LEG;

#procedure contractn0
  id n0.n0 = -1;
  #do V={v,w,j,s,z,D}
    #do P=1,3
      id n0.`V'`P' = 0;
    #enddo
  #enddo
#endprocedure

#procedure truncate(MAXP)
  if (count(ep,1) > `MAXP') discard;
#endprocedure

* gamma factors (relative orders up to eps^6)
#define G1 "(1 + ep^2/2*v1.v1 + 3/8*ep^4*v1.v1^2 + 5/16*ep^6*v1.v1^3)"
#define G2 "(1 + ep^2/2*v2.v2 + 3/8*ep^4*v2.v2^2 + 5/16*ep^6*v2.v2^3)"
#define G3 "(1 + ep^2/2*v3.v3 + 3/8*ep^4*v3.v3^2 + 5/16*ep^6*v3.v3^3)"

* the field of particle P (undifferentiated, HF) and its derivative d^r (DF), before the time derivatives are taken
#procedure legs
  #do P=1,3
    id HF(`P',i1?,i2?) = -4*m`P'*ep^4*`G`P''*(n0(i1)/ep + v`P'(i1))*(n0(i2)/ep + v`P'(i2))
                         *( R`P'(-1) + ep^2/2*N`P'^2*R`P'(1) + ep^4/24*N`P'^4*R`P'(3) );
    id DF(`P',i3?,i1?,i2?) = -4*m`P'*ep^4*`G`P''*(n0(i1)/ep + v`P'(i1))*(n0(i2)/ep + v`P'(i2))
                         *( (-ep*n0(i3)*N`P' - D`P'(i3))*R`P'(-1)
                          + ep^2/2*(-ep*n0(i3)*N`P'^3 - D`P'(i3)*N`P'^2)*R`P'(1)
                          + ep^4/24*(-ep*n0(i3)*N`P'^5 - D`P'(i3)*N`P'^4)*R`P'(3) );
  #enddo
#endprocedure

* apply the time derivatives d_t^N_P (derivation: jets shift by one, r_P picks up v_P.D_P)
#procedure timederivs
* one particle at a time: the marker e must not be shared by two derivations in the same pass
  #do it=1,5
    #do P=1,3
      if (count(N`P',1) >= 1);
        multiply MK`P'/N`P';
        id v`P' = v`P' + e*w`P';
        id w`P' = w`P' + e*j`P';
        id j`P' = j`P' + e*s`P';
        id s`P' = s`P' + e*z`P';
        id R`P'(n?) = R`P'(n)*(1 + e*v`P'.D`P');
      endif;
      .sort
      if (count(MK`P',1) >= 1);
        if (count(e,1) != 1) discard;
        id e = 1;
        id MK`P' = 1;
      endif;
      .sort
    #enddo
  #enddo
#endprocedure

* gradients with respect to y_P acting on functions of r12, r13, r23, y12, y13, y23, lnS, iS = 1/S
#procedure gradients(MAXD)
  id D1.D2 = q1.D1*q1.D2;
  id D1.D3 = q2.D1*q2.D3;
  id D2.D3 = q3.D2*q3.D3;
  #do it=1,`MAXD'
    #do P=1,3
      id once D`P'.X?^n?pos_ = DIR`P'(X)*MK`P'*D`P'.X^(n-1);
    #enddo
    if (count(MK1,1) >= 1);
      id y12 = y12 + e*DV;
      id y13 = y13 + e*DV;
      id r12^n? = r12^n + e*n*r12^(n-2)*DV.y12;
      id r13^n? = r13^n + e*n*r13^(n-2)*DV.y13;
      id lnS = lnS + e*iS*(DV.y12*r12^-1 + DV.y13*r13^-1);
      id iS^n? = iS^n - e*n*iS^(n+1)*(DV.y12*r12^-1 + DV.y13*r13^-1);
    endif;
    .sort
    if (count(MK1,1) >= 1);
      if (count(e,1) != 1) discard;
      id e = 1;
      id MK1 = 1;
      id DIR1(X?)*DV.Y? = X.Y;
    endif;
    if (count(MK2,1) >= 1);
      id y12 = y12 - e*DV;
      id y23 = y23 + e*DV;
      id r12^n? = r12^n - e*n*r12^(n-2)*DV.y12;
      id r23^n? = r23^n + e*n*r23^(n-2)*DV.y23;
      id lnS = lnS + e*iS*(-DV.y12*r12^-1 + DV.y23*r23^-1);
      id iS^n? = iS^n - e*n*iS^(n+1)*(-DV.y12*r12^-1 + DV.y23*r23^-1);
    endif;
    .sort
    if (count(MK2,1) >= 1);
      if (count(e,1) != 1) discard;
      id e = 1;
      id MK2 = 1;
      id DIR2(X?)*DV.Y? = X.Y;
    endif;
    if (count(MK3,1) >= 1);
      id y13 = y13 - e*DV;
      id y23 = y23 - e*DV;
      id r13^n? = r13^n - e*n*r13^(n-2)*DV.y13;
      id r23^n? = r23^n - e*n*r23^(n-2)*DV.y23;
      id lnS = lnS + e*iS*(-DV.y13*r13^-1 - DV.y23*r23^-1);
      id iS^n? = iS^n - e*n*iS^(n+1)*(-DV.y13*r13^-1 - DV.y23*r23^-1);
    endif;
    .sort
    if (count(MK3,1) >= 1);
      if (count(e,1) != 1) discard;
      id e = 1;
      id MK3 = 1;
      id DIR3(X?)*DV.Y? = X.Y;
    endif;
    id y12.y12 = r12^2;
    id y13.y13 = r13^2;
    id y23.y23 = r23^2;
    .sort
  #enddo
  #do Q={q1,q2,q3}
    id `Q'.`Q' = 3;
    id `Q'.DV?^2 = DV.DV;
    repeat id `Q'.DV?*`Q'.u? = DV.u;
  #enddo
  id y12.y12 = r12^2;
  id y13.y13 = r13^2;
  id y23.y23 = r23^2;
  id y12.y13 = (r12^2 + r13^2 - r23^2)/2;
  id y12.y23 = (r13^2 - r12^2 - r23^2)/2;
  id y13.y23 = (r13^2 + r23^2 - r12^2)/2;
#endprocedure

*======================================================================== vertex
Local LV =
   - 1/2*HF(i1,i2)*( DF(i1,i3,i4)*DF(i2,i3,i4) - cd*DF(i1,i3,i3)*DF(i2,i4,i4) )
   + HF(i1,i2)*DF(i3,i1,i4)*DF(i3,i2,i4)
   - cd*HF(i1,i2)*DF(i3,i1,i2)*DF(i3,i4,i4)
   - HF(i1,i2)*( DF(i3,i1,i4)*DF(i4,i2,i3) - DF(i3,i1,i3)*DF(i4,i2,i4) );
id HF(i1?,i2?) = HF(1,i1,i2) + HF(2,i1,i2) + HF(3,i1,i2);
id DF(i1?,i2?,i3?) = DF(1,i1,i2,i3) + DF(2,i1,i2,i3) + DF(3,i1,i2,i3);
.sort
* one leg on each particle
if ( count(HF,1,DF,1) != 3 ) discard;
id HF(1,?a) = HF(1,?a)*m1;  id DF(1,?a) = DF(1,?a)*m1;
id HF(2,?a) = HF(2,?a)*m2;  id DF(2,?a) = DF(2,?a)*m2;
id HF(3,?a) = HF(3,?a)*m3;  id DF(3,?a) = DF(3,?a)*m3;
if ( (count(m1,1) != 1) || (count(m2,1) != 1) || (count(m3,1) != 1) ) discard;
id m1 = 1; id m2 = 1; id m3 = 1;
.sort
#call legs
id cd = 1/2;
#call truncate(`NMAX')
.sort
#call contractn0
#call truncate(`NMAX')
.sort
#call timederivs
id R1(n1?)*R2(n2?)*R3(n3?) = UU(n1,n2,n3);
#include tri3pt.h
* the prefactor: m1 m2 m3 were divided out; (c^4/(32 pi G)) * (-4 pi) = -1/(8 eps^4); the legs carry -4 m each
multiply -1/8*ep^-4;
.sort
#call gradients(8)
.sort

*======================================================================== contact terms
* L_A^(2) = (m_A/eps^2) [ gamma_A/2 * eps^2 dg2 + gamma_A^3/8 * eps^4 dg1^2 ]
*   dg1 = 1/2 M1 u.u - h(u,u),   dg2 = (1/8 M1^2 - 1/4 hh) u.u - 1/2 M1 h(u,u) + (h eta h)(u,u)
#define GC1 "(1 + 3/2*ep^2*v1.v1 + 15/8*ep^4*v1.v1^2 + 35/16*ep^6*v1.v1^3)"
#define GC2 "(1 + 3/2*ep^2*v2.v2 + 15/8*ep^4*v2.v2^2 + 35/16*ep^6*v2.v2^3)"
#define GC3 "(1 + 3/2*ep^2*v3.v3 + 15/8*ep^4*v3.v3^2 + 35/16*ep^6*v3.v3^3)"
#define B "0"
#define C "0"
#do A=1,3
Local LC`A' = m`A'*ep^-2*(
    `G`A''/2*ep^2*( (1/8*HF(i1,i1)*HF(i2,i2) - 1/4*HF(i1,i2)*HF(i1,i2))*(-ep^-2+v`A'.v`A')
                    - 1/2*HF(i1,i1)*HF(i2,i3)*(n0(i2)/ep+v`A'(i2))*(n0(i3)/ep+v`A'(i3))
                    + HF(i2,i1)*HF(i1,i3)*(n0(i2)/ep+v`A'(i2))*(n0(i3)/ep+v`A'(i3)) )
  + `GC`A''/8*ep^4*( 1/2*HF(i1,i1)*(-ep^-2+v`A'.v`A') - HF(i2,i3)*(n0(i2)/ep+v`A'(i2))*(n0(i3)/ep+v`A'(i3)) )
                  *( 1/2*HF(i4,i4)*(-ep^-2+v`A'.v`A') - HF(i5,i6)*(n0(i5)/ep+v`A'(i5))*(n0(i6)/ep+v`A'(i6)) ) );
#enddo
* the fields of the two other particles; one of each
#do A=1,3
  #if `A'==1
    #redefine B "2"
    #redefine C "3"
  #elseif `A'==2
    #redefine B "1"
    #redefine C "3"
  #else
    #redefine B "1"
    #redefine C "2"
  #endif
  if (expression(LC`A'));
    id HF(i1?,i2?) = HF(`B',i1,i2) + HF(`C',i1,i2);
  endif;
#enddo
.sort
#do A=1,3
  if (expression(LC`A'));
    if ( count(HF,1) != 2 ) discard;
  endif;
#enddo
.sort
#do A=1,3
  if (expression(LC`A'));
    #do P=1,3
      id HF(`P',?a) = HF(`P',?a)*m`P';
    #enddo
  endif;
#enddo
.sort
#do A=1,3
  #if `A'==1
    #redefine B "2"
    #redefine C "3"
  #elseif `A'==2
    #redefine B "1"
    #redefine C "3"
  #else
    #redefine B "1"
    #redefine C "2"
  #endif
  if (expression(LC`A'));
    if ( (count(m`B',1) != 1) || (count(m`C',1) != 1) ) discard;
    id m`B' = 1; id m`C' = 1;
  endif;
#enddo
.sort
#call legs
#call truncate(`NMAX')
.sort
#call contractn0
#call truncate(`NMAX')
.sort
#call timederivs
* the fields at y_A: r_P -> r_AP
if (expression(LC1));
  id R2(n?) = r12^n;  id R3(n?) = r13^n;
endif;
if (expression(LC2));
  id R1(n?) = r12^n;  id R3(n?) = r23^n;
endif;
if (expression(LC3));
  id R1(n?) = r13^n;  id R2(n?) = r23^n;
endif;
.sort
#call gradients(8)
.sort

*======================================================================== total
Local L = LV + LC1 + LC2 + LC3;
.sort
Drop LV,LC1,LC2,LC3;
#call truncate(`LMAX')
if (count(ep,1) < 2) discard;
id lnS = lnS + kap;
* checks: no left-over operators, n0 or 5th derivatives
.sort
Local CHK = L;
if (expression(CHK));
  id ep = 1;
  if ( count(D1,1,D2,1,D3,1,z1,1,z2,1,z3,1,n0,1,N1,1,N2,1,N3,1,DV,1) == 0 ) discard;
endif;
.sort
Print CHK;
.sort
Drop CHK;
Bracket ep;
Format nospaces;
Format 255;
Print +s L;
.sort
#remove <g2tri_`NMAX'.out>
#write <g2tri_`NMAX'.out> "%E", L
.end
