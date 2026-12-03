"""Two-loop massless propagator integrals with integer indices in d dimensions (momentum space, Euclidean):

  K(a1,a2,a3,a4,a5) = int d^dk d^dq / pi^d  1/[ (k^2)^a1 (q^2)^a2 ((k-p)^2)^a3 ((q-p)^2)^a4 ((k-q)^2)^a5 ]  =  C(a; d) (p^2)^(d - sum a)

reduced to Gamma functions by integration by parts (triangle rule), docs/fokker_3pn.md section 11.
One loop:  int d^dk/pi^(d/2) 1/[(k^2)^al ((k-p)^2)^be] = G(al,be) (p^2)^(d/2-al-be),
           G(al,be) = Gam(d/2-al) Gam(d/2-be) Gam(al+be-d/2) / (Gam(al) Gam(be) Gam(d-al-be)).
Tensor one-loop (used when the line k-q is a numerator):
  int d^dk/pi^(d/2) k^{m1..mn}/[(k^2)^al ((k-p)^2)^be] = (p^2)^(d/2-al-be) sum_r G(al,be;n,r) (p^2)^r { [delta]^r [p]^(n-2r) },
  G(al,be;n,r) = Gam(al+be-r-d/2) Gam(d/2-al+n-r) Gam(d/2-be+r) / (2^r Gam(al) Gam(be) Gam(d-al-be+n)).
The functions return sympy expressions in the symbol d (exact); `num` evaluates numerically at a given d."""
import sympy as sp, functools
d=sp.Symbol('d')
def G(al,be):
    al=sp.sympify(al); be=sp.sympify(be)
    if (al.is_integer and al<=0) or (be.is_integer and be<=0): return sp.Integer(0)
    return sp.gamma(d/2-al)*sp.gamma(d/2-be)*sp.gamma(al+be-d/2)/(sp.gamma(al)*sp.gamma(be)*sp.gamma(d-al-be))
def Gt(al,be,n,r):
    al=sp.sympify(al); be=sp.sympify(be)
    if (al.is_integer and al<=0) or (be.is_integer and be<=0): return sp.Integer(0)
    return sp.gamma(al+be-r-d/2)*sp.gamma(d/2-al+n-r)*sp.gamma(d/2-be+r)/(2**r*sp.gamma(al)*sp.gamma(be)*sp.gamma(d-al-be+n))
@functools.lru_cache(None)
def kite(a1,a2,a3,a4,a5):
    """coefficient C(a; d) for integer indices (any sign)"""
    if a5==0: return G(a1,a3)*G(a2,a4)
    if a5<0: return _numerator5(a1,a2,a3,a4,-a5)
    if a2<=0 and a4<=0: return sp.Integer(0)     # q-integral scaleless
    if a1<=0 and a3<=0: return sp.Integer(0)
    if a1==0: return G(a3,a5)*G(a2,a3+a4+a5-d/2)
    if a3==0: return G(a1,a5)*G(a1+a2+a5-d/2,a4)
    if a2==0: return G(a4,a5)*G(a1,a3+a4+a5-d/2)
    if a4==0: return G(a2,a5)*G(a1+a2+a5-d/2,a3)
    # here a5 > 0 and a1..a4 are all nonzero.  Triangle rules (integration by parts with d/dk.(k-q) resp. d/dq.(q-k)):
    #   k-loop (lines 1,3,5): (d-a1-a3-2a5) K = a1 1+(5- - 2-) K + a3 3+(5- - 4-) K
    #   q-loop (lines 2,4,5): (d-a2-a4-2a5) K = a2 2+(5- - 1-) K + a4 4+(5- - 3-) K
    # Termination: the k-rule lowers mu_k = a5 + max(a2,0) + max(a4,0) + max(-a1,0) + max(-a3,0) by at least one in every term unless a
    # numerator sits on line 2 or 4 "opposite" to the raised line; the admissible cases are selected explicitly, anything else is refused.
    neg=[i for i,a in enumerate((a1,a2,a3,a4),1) if a<0]
    if set(neg)<={1,3} or neg in ([1,2],[3,4]): rule='k'
    elif set(neg)<={2,4}: rule='q'
    elif neg==[1,4]: return _diagonal(a1,a2,a3,a4,a5)
    elif neg==[2,3]: return _diagonal(a2,a1,a4,a3,a5)          # symmetry k <-> q
    else: raise NotImplementedError('unexpected pattern of numerators: %s'%((a1,a2,a3,a4,a5),))
    if rule=='q':
        return (a2*(kite(a1,a2+1,a3,a4,a5-1)-kite(a1-1,a2+1,a3,a4,a5))+a4*(kite(a1,a2,a3,a4+1,a5-1)-kite(a1,a2,a3-1,a4+1,a5)))/(d-a2-a4-2*a5)
    return (a1*(kite(a1+1,a2,a3,a4,a5-1)-kite(a1+1,a2-1,a3,a4,a5))+a3*(kite(a1,a2,a3+1,a4,a5-1)-kite(a1,a2,a3+1,a4-1,a5)))/(d-a1-a3-2*a5)
def _diagonal(a1,a2,a3,a4,a5):
    """numerators (k^2)^n ((q-p)^2)^m, n = -a1, m = -a4 (lines 2, 3, 5 present): nested one-loop integrals.
       ((q-p)^2)^m = sum_{i+j+s=m} m!/(i!j!s!) (q^2)^i (p^2)^j (-2 q.p)^s;  the q-integral (lines 2, 5; external momentum k) with the tensor formula gives
       (k^2)^(d/2-a2+i-a5+r) (p^2)^r (k.p)^(s-2r);  (k.p)^M = ((k^2 + p^2 - (k-p)^2)/2)^M;  the k-integral (lines 1 with a non-integer index, 3) is a G."""
    n=-a1; m=-a4; tot=0
    for i in range(m+1):
        for j in range(m+1-i):
            s=m-i-j; mult=sp.factorial(m)/(sp.factorial(i)*sp.factorial(j)*sp.factorial(s))*(-2)**s
            for r in range(s//2+1):
                c=Gt(a2-i,a5,s,r)*sp.factorial(s)/(2**r*sp.factorial(r)*sp.factorial(s-2*r))
                if c==0: continue
                M=s-2*r
                for u in range(M+1):
                    for v in range(M+1-u):
                        x=M-u-v; cm=sp.factorial(M)/(sp.factorial(u)*sp.factorial(v)*sp.factorial(x))*(-1)**x/sp.Integer(2)**M
                        tot+=mult*c*cm*G(a2+a5-i-r-u-n-d/2,a3-x)
    return tot
def _numerator5(a1,a2,a3,a4,n):
    """((k-q)^2)^n in the numerator: (k^2 + q^2 - 2 k.q)^n, the k-integral done with the tensor formula"""
    tot=0
    for i in range(n+1):
        for j in range(n+1-i):
            s=n-i-j; mult=sp.factorial(n)/(sp.factorial(i)*sp.factorial(j)*sp.factorial(s))*(-2)**s
            # int_k k^{mu_1..mu_s}/(k^(2(a1-i)) (k-p)^(2a3)) contracted with q^{mu}:  sum_r Gt (p^2)^r N(s,r) (q^2)^r (q.p)^(s-2r)
            al=a1-i
            for r in range(s//2+1):
                c=Gt(al,a3,s,r)*sp.factorial(s)/(2**r*sp.factorial(r)*sp.factorial(s-2*r))
                if c==0: continue
                # (q.p)^(s-2r) = ((q^2 + p^2 - (q-p)^2)/2)^(s-2r);  remaining q-integral: 1/((q^2)^(a2-j-r) ((q-p)^2)^a4) with numerators
                m=s-2*r
                for u in range(m+1):
                    for w in range(m+1-u):
                        x=m-u-w; cm=sp.factorial(m)/(sp.factorial(u)*sp.factorial(w)*sp.factorial(x))*(-1)**x/sp.Integer(2)**m
                        tot+=mult*c*cm*G(a2-j-r-u,a4-x)       # (q^2)^u (p^2)^w ((q-p)^2)^x
    return tot
def num(expr,dv,prec=30):
    return sp.N(expr.subs(d,dv),prec)
if __name__=='__main__':
    dv=sp.Rational(37,10)
    # (1) tensor formula against scalar identities:  int k.p/(...) = [G(al-1,be) + G(al,be) - G(al,be-1)]/2 (p^2)
    for al,be in ((1,1),(2,1),(1,sp.Rational(3,2)),(sp.Rational(5,3),2)):
        lhs=Gt(al,be,1,0); rhs=(G(al-1,be)+G(al,be)-G(al,be-1))/2
        t2=d*Gt(al,be,2,1)+Gt(al,be,2,0); r2=G(al-1,be)                                    # trace of the rank-2 integral = int k^2/(...)
        pp=Gt(al,be,2,1)+Gt(al,be,2,0); rpp=(G(al-2,be)+G(al,be)+G(al,be-2)+2*G(al-1,be)-2*G(al-1,be-1)-2*G(al,be-1))/4   # (k.p)^2
        print('one-loop tensor checks (al,be)=',(al,be),':',num(lhs-rhs,dv,15),num(t2-r2,dv,15),num(pp-rpp,dv,15))
    # (2) consistency of the reduction: the same integral through the two different triangle rules, and symmetries
    k=lambda *a: num(kite(*a),dv,20)
    def kite_q(a1,a2,a3,a4,a5): return (a2*(kite(a1,a2+1,a3,a4,a5-1)-kite(a1-1,a2+1,a3,a4,a5))+a4*(kite(a1,a2,a3,a4+1,a5-1)-kite(a1,a2,a3-1,a4+1,a5)))/(d-a2-a4-2*a5)
    for a in ((1,1,1,1,1),(2,1,1,1,1),(1,2,1,1,2),(1,1,2,1,1),(2,1,1,2,1)):
        print('kite',a,'=',k(*a),'  via the other loop:',num(kite_q(*a),dv,20),'  mirror (1<->2,3<->4):',k(a[1],a[0],a[3],a[2],a[4]),'  (1<->3,2<->4):',k(a[2],a[3],a[0],a[1],a[4]))
    # (3) numerator on the central line against the expansion  (k-q)^2 = k^2 + q^2 - 2 k.q  with k.q reduced through p:
    #     here checked through the IBP identity (d - a1 - a3 - 2 a5) K = ... at a5 = 0 -> involves a5 = -1
    for a in ((1,1,1,1),(2,1,1,1),(1,2,2,1)):
        a1,a2,a3,a4=a; a5=0
        lhs=(d-a1-a3-2*a5)*kite(a1,a2,a3,a4,a5)
        rhs=a1*(kite(a1+1,a2,a3,a4,a5-1)-kite(a1+1,a2-1,a3,a4,a5))+a3*(kite(a1,a2,a3+1,a4,a5-1)-kite(a1,a2,a3+1,a4-1,a5))
        print('IBP identity with a numerator on line 5, indices',a,': lhs - rhs =',num(lhs-rhs,dv,15))
    # (4) d -> 3: the basic kite; in d = 3 it is finite
    v=[sp.N(kite(1,1,1,1,1).subs(d,3+sp.Rational(1,10**k)),30) for k in (8,9)]
    print('kite(1,1,1,1,1) at d -> 3:',v[1],'  /pi^5 =',sp.N(v[1]/sp.pi**5,15),'  (pi^2/... candidates)  2*v0-v1 check:',sp.N(v[0]-v[1],5))
