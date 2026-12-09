"""Writes the FORM program acc3.frm that derives the 2PN acceleration of body 1 of three bodies, in vector form, from
the harmonic-gauge 2PN Lagrangian of docs/fokker_2pn.md (5.1)-(6.3)  (G = 1; the same terms as
sims/three_body/fokker_L.py).

Method (all in FORM, exact rational arithmetic):
  m_1 a_1.DV = dL/dy_1.DV - d/dt (dL/dv_1.DV) + d^2/dt^2 (dL/da_1.DV)        (DV: constant test vector)
with L = L0 + ep^2 L2 + ep^4 L4, and the accelerations / jerks / snaps on the right replaced order by order:
  a_b -> a_b^N + ep^2 a_b^(1),   j_b -> d/dt a_b^N,   k_b -> d^2/dt^2 a_b^N   (order reduction),
so that a_1 = a_1^N + ep^2 a_1^(1) + ep^4 a_1^(2).
Variables: y12 = y_1 - y_2, y13 = y_1 - y_3 (y23 = y13 - y12 is eliminated), r12, r13, r23, S = r12 + r13 + r23,
velocities v1, v2, v3.  Derivatives are taken with a first-order parameter e (x -> x + e dx, keep e^1).

  python3 gen_acc3.py > acc3.frm ;  form acc3.frm     (writes acc3_F.out: the expression m_1-divided a_1.DV as a
  polynomial in ep; see acc3_tex.py for the conversion to formulas and acc3_check.py for the numerical check)."""
PAIRS = {(1, 2): 'y12', (1, 3): 'y13', (2, 3): 'y23'}
def R(a, b): return 'r%d%d' % (min(a, b), max(a, b))
def Y(a, b): return (1, PAIRS[(a, b)]) if a < b else (-1, PAIRS[(b, a)])
def nd(a, b, P):
    """n_ab . P"""
    s, y = Y(a, b)
    return '(%s%s.%s)*%s^-1' % ('-' if s < 0 else '', y, P, R(a, b))
def nn(p, q):
    """n_p . n_q for pairs p = (a, b), q = (c, d)"""
    s1, y1 = Y(*p); s2, y2 = Y(*q)
    return '(%s%s.%s)*%s^-1*%s^-1' % ('-' if s1 * s2 < 0 else '', y1, y2, R(*p), R(*q))
def others(a): return [b for b in (1, 2, 3) if b != a]
def U(a): return '(' + ' + '.join('m%d*%s^-1' % (b, R(a, b)) for b in others(a)) + ')'
def Vdot(a, P): return '(' + ' + '.join('m%d*v%d.%s*%s^-1' % (b, b, P, R(a, b)) for b in others(a)) + ')'
def DeltaC(a, b, c, P, Q):
    """Delta^(a)_ij(b,c) P^i Q^j, eq. (4.1)"""
    if b == a and c == a: return None
    if b == c:
        return '((%s.%s) - %s*%s)*%s^-2/4' % (P, Q, nd(a, b, P), nd(a, b, Q), R(a, b))
    if b == a or c == a:
        o = c if b == a else b
        return '(2*%s*%s - (%s.%s))*%s^-2/2' % (nd(a, o, P), nd(a, o, Q), P, Q, R(a, o))
    return ('( -((%s.%s) - %s*%s)*%s^-1*S^-1 + (%s - %s)*(%s + %s)*S^-2 )'
            % (P, Q, nd(b, c, P), nd(b, c, Q), R(b, c), nd(b, c, P), nd(a, b, P), nd(a, c, Q), nd(b, c, Q)))
def DeltaTr(a, b, c):
    if b == a and c == a: return None
    if b == c: return '(%s^-2/2)' % R(a, b)
    if b == a or c == a:
        o = c if b == a else b
        return '(-%s^-2/2)' % R(a, o)
    return ('( -2*%s^-1*S^-1 + (%s + 1 - %s - %s)*S^-2 )'
            % (R(b, c), nn((b, c), (a, c)), nn((a, b), (a, c)), nn((a, b), (b, c))))
def Nnum(x, y, z):
    return ('(-2*{z}^6 + 2*({x}+{y})*{z}^5 + 2*({x}^2+{y}^2)*{z}^4 - 2*({x}^3+{y}^3)*{z}^3 - 15/8*{x}*{y}*{z}^4 - {x}*{y}*({x}+{y})*{z}^3'
            ' + 3/4*{x}*{y}*({x}^2+{y}^2)*{z}^2 - {x}^2*{y}^2*{z}^2 + 1/8*{x}*{y}*({x}^4+{y}^4) - 1/4*{x}^3*{y}^3)').format(x=x, y=y, z=z)

L0 = ' + '.join('m%d*v%d.v%d/2' % (a, a, a) for a in (1, 2, 3)) + ' + ' + ' + '.join('m%d*%s/2' % (a, U(a)) for a in (1, 2, 3))
L2 = []
for a in (1, 2, 3):
    L2.append('m%d*v%d.v%d^2/8' % (a, a, a))
    for b in others(a):
        L2.append('m%d*m%d*%s^-1*(3/2*v%d.v%d - 7/4*v%d.v%d - 1/4*%s*%s)' % (a, b, R(a, b), a, a, a, b, nd(a, b, 'v%d' % a), nd(a, b, 'v%d' % b)))
    L2.append('-m%d*%s^2/2' % (a, U(a)))
L4 = []
for a in (1, 2, 3):
    va = 'v%d' % a; va2 = '%s.%s' % (va, va)
    Wvv = ['m%d*((v%d.%s)^2 - v%d.v%d*%s)*%s^-1' % (b, b, va, b, b, va2, R(a, b)) for b in others(a)]
    Wtr = ['m%d*(-2*v%d.v%d)*%s^-1' % (b, b, b, R(a, b)) for b in others(a)]
    Qa = []; TWC = []
    for b in (1, 2, 3):
        for c in (1, 2, 3):
            if DeltaTr(a, b, c) is None: continue
            w = 'm%d*m%d' % (b, c); vb = 'v%d' % b; vc = 'v%d' % c
            Wvv.append('-%s*%s' % (w, DeltaC(a, b, c, va, va)))
            Wtr.append('-%s*%s' % (w, DeltaTr(a, b, c)))
            Qa.append('%s*(6*%s - 8*%s + 8*(%s.%s)*%s + 4*%s)' % (w, DeltaC(a, b, c, vb, vc), DeltaC(a, b, c, vc, vb), vb, vc, DeltaTr(a, b, c), DeltaC(a, b, c, va, vc)))
            TWC.append('-%s*(%s - %s*%s)' % (w, DeltaC(a, b, c, va, va), va2, DeltaTr(a, b, c)))
    L4.append('m%d*( %s^3/16 + 7/8*%s*%s^2 + 7/4*%s^2*%s + %s^3/4 - 2*%s*%s + 4*%s*%s + (%s) - %s*(%s)/2 )'
              % (a, va2, U(a), va2, U(a), va2, U(a), Vdot(a, va), va2, U(a), Vdot(a, va), ' + '.join(Wvv), U(a), ' + '.join(Wtr)))
    L4.append('m%d*( %s )' % (a, ' + '.join(Qa + TWC)))
def s(a): return '(3/2*v%d.v%d - %s)' % (a, a, U(a))
TD = []
for a in (1, 2, 3):
    for b in others(a):
        vb = 'v%d' % b
        L4.append('m%d*m%d*%s*%s*%s^-1/2' % (a, b, s(a), s(b), R(a, b)))
        L4.append('m%d*%s*m%d*((%s.%s - (%s)^2)*%s^-1 - %s)/2' % (a, s(a), b, vb, vb, nd(a, b, vb), R(a, b), nd(a, b, 'a%d' % b)))
        L4.append('m%d*m%d*TD%d%d/48' % (a, b, a, b))
        TD.append((a, b))
        L4.append('m%d*m%d*( a%d.a%d*%s - a%d.v%d*%s + v%d.a%d*%s - v%d.v%d*(v%d.v%d - %s*%s)*%s^-1 )'
                  % (a, b, a, b, R(a, b), a, b, nd(a, b, 'v%d' % b), a, b, nd(a, b, 'v%d' % a), a, b, a, b, nd(a, b, 'v%d' % a), nd(a, b, 'v%d' % b), R(a, b)))
for a in (1, 2, 3):
    for b in (1, 2, 3):
        if a < b: L4.append('3*m%d^2*m%d^2*%s^-3' % (a, b, R(a, b)))
    b, c = others(a)
    x, y, z = R(a, b), R(a, c), R(b, c)
    L4.append('-m%d^2*m%d*m%d*%s*%s^-3*%s^-3*%s^-3' % (a, b, c, Nnum(x, y, z), x, y, z))

AN = {1: '-m2*r12^-3*y12 - m3*r13^-3*y13', 2: 'm1*r12^-3*y12 - m3*r23^-3*y23', 3: 'm1*r13^-3*y13 + m2*r23^-3*y23'}
ZSET = ['y12', 'y13', 'v1', 'v2', 'v3', 'DV']
# position variations: body -> {vector: sign}
DPOS = {1: {'y12': 1, 'y13': 1}, 2: {'y12': -1}, 3: {'y13': -1}}
def dr(pair, sign_of):
    """(r_pair)^-1 * y_pair . delta   as a FORM string, with y23 = y13 - y12"""
    if pair == 'r12': return ('%+d*r12^-1*y12.DV' % sign_of.get('y12', 0)) if sign_of.get('y12', 0) else None
    if pair == 'r13': return ('%+d*r13^-1*y13.DV' % sign_of.get('y13', 0)) if sign_of.get('y13', 0) else None
    s13, s12 = sign_of.get('y13', 0), sign_of.get('y12', 0)          # delta y23 = s13 DV - s12 DV
    k = s13 - s12
    return ('%+d*r23^-1*(y13.DV - y12.DV)' % k) if k else None

P = print
P('#-'); P('Off statistics;')
P('Symbols m1,m2,m3,e,ep,n,r12,r13,r23,S,t1,t2,t3,t4,xx,n1,n2,n3,n4;')
P('Vectors y12,y13,y23,v1,v2,v3,a1,a2,a3,j1,j2,j3,k1,k2,k3,q1,q2,q3,DV,W,DLT;')
P('CFunction TT;')
P('''
#procedure canon
  id y23 = y13 - y12;
  id y12.y12 = r12^2;
  id y13.y13 = r13^2;
  id y12.y13 = (r12^2 + r13^2 - r23^2)/2;
#endprocedure

#procedure first
  if (count(e,1) != 1) discard;
  id e = 1;
  #call canon
#endprocedure

* total time derivative (positions, velocities, accelerations, jerks all move); terms of order e^2 are dropped
* after every substitution (otherwise the intermediate expansion is huge)
#procedure ddt
  id S^n? = S^n + n*e*S^(n-1)*( r12^-1*(y12.v1 - y12.v2) + r13^-1*(y13.v1 - y13.v3) + r23^-1*(y13.v2 - y13.v3 - y12.v2 + y12.v3) );
  if (count(e,1) > 1) discard;
  id r12^n? = r12^n + n*e*r12^(n-2)*(y12.v1 - y12.v2);
  if (count(e,1) > 1) discard;
  id r13^n? = r13^n + n*e*r13^(n-2)*(y13.v1 - y13.v3);
  if (count(e,1) > 1) discard;
  id r23^n? = r23^n + n*e*r23^(n-2)*(y13.v2 - y13.v3 - y12.v2 + y12.v3);
  if (count(e,1) > 1) discard;
  id y12 = y12 + e*(v1 - v2);
  if (count(e,1) > 1) discard;
  id y13 = y13 + e*(v1 - v3);
  if (count(e,1) > 1) discard;
  #do b=1,3
    id v`b' = v`b' + e*a`b';
    if (count(e,1) > 1) discard;
  #enddo
  #do b=1,3
    id a`b' = a`b' + e*j`b';
    if (count(e,1) > 1) discard;
  #enddo
  #do b=1,3
    id j`b' = j`b' + e*k`b';
    if (count(e,1) > 1) discard;
  #enddo
  #call first
#endprocedure
''')
for A in (1, 2, 3):
    so = DPOS[A]
    P('#procedure dpos%d' % A)
    parts = [x for x in (dr('r12', so), dr('r13', so), dr('r23', so)) if x]
    P('  id S^n? = S^n + n*e*S^(n-1)*( %s );' % ' '.join(parts)); P('  if (count(e,1) > 1) discard;')
    for rn, yy in (('r12', 'y12.DV'), ('r13', 'y13.DV')):
        d = dr(rn, so)
        if d: P('  id %s^n? = %s^n + n*e*%s^(n-2)*(%+d*%s);' % (rn, rn, rn, so[rn.replace('r', 'y')], yy)); P('  if (count(e,1) > 1) discard;')
    k = so.get('y13', 0) - so.get('y12', 0)
    if k: P('  id r23^n? = r23^n + n*e*r23^(n-2)*(%+d)*(y13.DV - y12.DV);' % k); P('  if (count(e,1) > 1) discard;')
    for yv, sg in so.items():
        P('  id %s = %s %s e*DV;' % (yv, yv, '+' if sg > 0 else '-')); P('  if (count(e,1) > 1) discard;')
    P('  #call first'); P('#endprocedure')
    P('#procedure dvel%d' % A); P('  id v%d = v%d + e*DV;' % (A, A)); P('  #call first'); P('#endprocedure')
    P('#procedure dacc%d' % A); P('  id a%d = a%d + e*DV;' % (A, A)); P('  #call first'); P('#endprocedure')
P('#procedure subN')
for b in (1, 2, 3): P('  id a%d = %s;' % (b, AN[b]))
P('  #call canon'); P('#endprocedure')

# ---- D_a D_b r_ab^3 ----
for a, b in TD:
    sg, yv = Y(a, b)
    P('Local TD%d%d = %s^3*(1 + 3/2*xx + 3/8*xx^2 - 1/16*xx^3 + 3/128*xx^4)*t1^10*t2^10*t3^10*t4^10;' % (a, b, R(a, b)))
    P('id xx = (%s2*%s.DLT + DLT.DLT)*%s^-2;' % ('-' if sg < 0 else '', yv, R(a, b)))
    P('id DLT = t1*v%d + t2*v%d + t3*a%d + t4*a%d;' % (a, b, a, b))
    P('id t1^n1?*t2^n2?*t3^n3?*t4^n4? = TT(n1-10,n2-10,n3-10,n4-10);')
    P('id TT(2,2,0,0) = 4;'); P('id TT(2,0,0,1) = -2;'); P('id TT(0,2,1,0) = 2;'); P('id TT(0,0,1,1) = -1;'); P('id TT(?a) = 0;')
    P('#call canon'); P('.sort'); P('Hide;')
P('Local L0 = %s;' % L0)
P('Local L2 = %s;' % '\n  + '.join(L2))
P('Local L4 = %s;' % '\n  + '.join(L4))
P('#call canon'); P('.sort'); P('Hide;')
# ---- order ep^2: R1_b = dL2/dy_b.DV - d/dt(dL2/dv_b.DV) ----
for b in (1, 2, 3):
    P('Local DY2x%d = L2;' % b); P('#call dpos%d' % b); P('.sort'); P('Hide;')
    P('Local DV2x%d = L2;' % b); P('#call dvel%d' % b); P('.sort'); P('#call ddt'); P('.sort'); P('Hide;')
    P('Local R1x%d = DY2x%d - DV2x%d;' % (b, b, b)); P('.sort'); P('Hide;')
    # 1PN acceleration of body b contracted with W, and its contractions with the vectors of ZSET
    P('Local A1x%d = R1x%d*m%d^-1;' % (b, b, b)); P('id DV = W;'); P('#call subN'); P('.sort'); P('Hide;')
    for z in ZSET:
        P('Local Qx%dx%s = A1x%d;' % (b, z, b)); P('id W = %s;' % z); P('#call canon'); P('.sort'); P('Hide;')
    # Newtonian jerk and snap
    P('Local JNx%d = a%d.W;' % (b, b)); P('#call subN'); P('.sort'); P('#call ddt'); P('.sort'); P('Hide;')
    P('Local KNx%d = JNx%d;' % (b, b)); P('#call ddt'); P('#call subN'); P('.sort'); P('Hide;')
    for z in ZSET:
        P('Local Jx%dx%s = JNx%d;' % (b, z, b)); P('id W = %s;' % z); P('#call canon'); P('.sort'); P('Hide;')
        P('Local Kx%dx%s = KNx%d;' % (b, z, b)); P('id W = %s;' % z); P('#call canon'); P('.sort'); P('Hide;')
# ---- order ep^4 for body 1 ----
P('Local DY4 = L4;'); P('#call dpos1'); P('.sort'); P('Hide;')
P('Local DV4 = L4;'); P('#call dvel1'); P('.sort'); P('#call ddt'); P('.sort'); P('Hide;')
P('Local DA4 = L4;'); P('#call dacc1'); P('.sort'); P('#call ddt'); P('.sort'); P('#call ddt'); P('.sort'); P('Hide;')
P('Local DY0 = L0;'); P('#call dpos1'); P('.sort'); P('Hide;')
P('Local F = (DY0 + ep^2*R1x1 + ep^4*(DY4 - DV4 + DA4))*m1^-1;')
for b in (1, 2, 3):
    for z in ZSET:
        P('id k%d.%s = Kx%dx%s;' % (b, z, b, z))
for b in (1, 2, 3):
    for z in ZSET:
        P('id j%d.%s = Jx%dx%s;' % (b, z, b, z))
for b in (1, 2, 3): P('id a%d = %s + ep^2*q%d;' % (b, AN[b], b))
P('if (count(ep,1) > 4) discard;')
P('#call canon')
for b in (1, 2, 3):
    for z in ZSET:
        P('id q%d.%s = Qx%dx%s;' % (b, z, b, z))
P('if (count(ep,1) > 4) discard;')
P('#call canon')
P('.sort')
P('* use S = r12 + r13 + r23 to remove r23 from numerators over S')
P('repeat id S^-1*r23 = 1 - S^-1*r12 - S^-1*r13;')
P('.sort')
P('* nothing unreduced may be left')
P('if (count(a1,1,a2,1,a3,1,j1,1,j2,1,j3,1,k1,1,k2,1,k3,1,q1,1,q2,1,q3,1,W,1,e,1) != 0) exit "unreduced term";')
P('.sort')
P('Format nospaces;')
P('#write <acc3_F.out> "%e", F')
P('#$n = termsin_(F);')
P('#message terms in F: `$n\'')
P('.end')
