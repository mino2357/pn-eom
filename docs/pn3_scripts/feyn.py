"""Momentum-space evaluation of tree diagrams of the Fokker action with abstract scalar products (valid in d dimensions).

Conventions (c = 1; w is the PN bookkeeping parameter, w = 1/c):
  potential of particle P:  h_P^{mu nu}(x,t) = -4 G m_P sum_j d_t^(2j) [ S^{mu nu}(t) u_j(x - y_P(t)) ],   S = gamma U U,  U = (1, w v),
  u_j = Delta^-j u_0,  u_0 = ktilde r^(2-d)  <->  4 pi/k^2,   u_j <-> 4 pi (-1)^j/k^(2j+2)      (int_k = int d^dk/(2 pi)^d, e^{ik.(x-y)})
  spatial derivative d_i -> i k_i;  time derivative of [S e^{-ik.y(t)}]: D_t with D_t e^{-ik.y} = -i w (k.v) e^{-ik.y}, D_t v = w a.
A 4-vector is (time component, {name of spatial vector: coefficient}); scalar products of spatial vectors are symbols 'x.y'.
Tensors are lists of terms (coefficient, X, Y) meaning coefficient * (X^mu Y^nu + Y^mu X^nu)/2."""
import sympy as sp, itertools, functools
w=sp.Symbol('w'); I=sp.I; dd=sp.Symbol('d')          # dd: space dimension
CD=sp.Symbol('cd')                                    # stands for 1/(d-1) (kept as a symbol during the algebra)
_NEXT={'va':'aa','vb':'ab'}                           # time derivative of the external vectors (higher derivatives are dropped)
_EXT=('va','vb','aa','ab'); ACTIVE=set(_EXT)
def set_active(names):
    """restrict to a sector: the external vectors not listed are set to zero from the start (call before creating any Leg)"""
    global ACTIVE; ACTIVE=set(names); assert ACTIVE<=set(_EXT)
def _on(n): return n not in _EXT or n in ACTIVE
def sdot(a,b):
    if not (_on(a) and _on(b)): return sp.Integer(0)
    a,b=sorted((a,b)); return sp.Symbol(a+'.'+b)
def trunc(ex,W):
    ex=sp.expand(ex); return sum(ex.coeff(w,k)*w**k for k in range(W+1))
class Vec:
    def __init__(s,t,sp_): s.t=sp.sympify(t); s.s={k:sp.sympify(v) for k,v in sp_.items() if v!=0 and _on(k)}
def mdot(X,Y):
    """Minkowski product (both indices up or both down)"""
    return -X.t*Y.t+sum(c1*c2*sdot(n1,n2) for n1,c1 in X.s.items() for n2,c2 in Y.s.items())
def Dt_scalar(ex):
    """time derivative of an expression in the scalar products"""
    out=0
    for s_ in ex.free_symbols:
        n=str(s_)
        if '.' not in n: continue
        a,b=n.split('.'); der=0
        if a in _NEXT: der+=w*sdot(_NEXT[a],b)
        if b in _NEXT: der+=w*sdot(a,_NEXT[b])
        if der!=0: out+=sp.diff(ex,s_)*der
    return out
def Dt_vec(X):
    """returns list of (coefficient, Vec) for d/dt of the vector"""
    s={}
    for n,c in X.s.items():
        if n in _NEXT: s[_NEXT[n]]=s.get(_NEXT[n],0)+c*w
        dc=Dt_scalar(c)
        if dc!=0: s[n]=s.get(n,0)+dc
    return Vec(Dt_scalar(X.t),s)
class Leg:
    """potential of particle P ('a' or 'b') with momentum named k; tens(n) = n-th time derivative (list of tensor terms), without -4 G m"""
    def __init__(s,P,k,W):
        s.P=P; s.k=k; s.W=W; s.IK=sp.Symbol('I_'+k)
        v='v'+P; U=Vec(1,{v:w})
        gam=trunc(sp.series((1-sp.Symbol('x'))**sp.Rational(-1,2),sp.Symbol('x'),0,W//2+2).removeO().subs(sp.Symbol('x'),w**2*sdot(v,v)),W)
        s.G=[[(gam,U,U)]]
        for m in range(1,2*(W//2)+3):
            new=[]
            for c,X,Y in s.G[-1]:
                c1=trunc(Dt_scalar(c)-I*w*sdot(k,v)*c,W)
                if c1!=0: new.append((c1,X,Y))
                for (X2,Y2) in ((Dt_vec(X),Y),(X,Dt_vec(Y))):
                    if X2.s or X2.t!=0:
                        if Y2.s or Y2.t!=0: new.append((trunc(c,W),X2,Y2))
            s.G.append([(c,X,Y) for c,X,Y in new if c!=0])
    @functools.lru_cache(None)
    def tens(s,n):
        out=[]
        for j in range(0,(s.W-n)//2+1 if n<=s.W else 0):
            pref=4*sp.pi*(-1)**j*s.IK**(j+1)       # the PN weight of d_t^(2j) is carried by the velocities
            for c,X,Y in s.G[2*j+n]:
                cc=trunc(pref*c*w**0,s.W)
                if cc!=0: out.append((cc,X,Y))
        return out
    def kvec(s): return {s.k:1}
class TestLeg:
    """symbolic tensor E = E1 E2 (symmetrized) with momentum given as a combination of other momenta (integration by parts)"""
    def __init__(s,name): s.name=name
# contraction of a (lower) derivative on leg L with an upper vector X:  X^0 d_t + X^i d_i  ->  options [(n_time, factor)]
def ctrDX(L,X):
    opts=[]
    if X.t!=0: opts.append((1,X.t))                         # one time derivative on the leg (its PN weight is carried by D_t)
    sp_=sum(c*sdot(L.k,n) for n,c in X.s.items())
    if sp_!=0: opts.append((0,I*sp_))
    return opts
def ctrDD(L1,L2):
    return [((1,1),-1),((0,0),-sdot(L1.k,L2.k))]            # -d_t d_t + d_i d_i
def F3(A,B,C,W,cd):
    """the cubic form (8.8) with undifferentiated factor A and differentiated factors B, C (Leg objects); returns a scalar expression"""
    tot=0; total=0
    half=sp.Rational(1,2)
    for cA,XA0,YA0 in A.tens(0):
        for XA,YA in ((XA0,YA0),(YA0,XA0)):
            for nB in (0,1):
                for nC in (0,1):
                    for cB,XB0,YB0 in B.tens(nB):
                        for XB,YB in ((XB0,YB0),(YB0,XB0)):
                            for cC,XC0,YC0 in C.tens(nC):
                                for XC,YC in ((XC0,YC0),(YC0,XC0)):
                                    pre=cA*cB*cC/8
                                    def pick(opts,n): return sum(f for (m,f) in opts if m==n)
                                    BC=mdot(XB,XC)*mdot(YB,YC); trB=mdot(XB,YB); trC=mdot(XC,YC)
                                    # T1, T2:  A^{rs} d_r B.. d_s C..
                                    f=pick(ctrDX(B,XA),nB)*pick(ctrDX(C,YA),nC)
                                    if f!=0: tot+=pre*f*(-half*BC+cd*half*trB*trC)
                                    # T3, T4: d_r B d^r C
                                    f=sum(ff for (m,ff) in ctrDD(B,C) if m==(nB,nC))
                                    if f!=0: tot+=pre*f*(mdot(XA,XB)*mdot(YA,XC)*mdot(YB,YC)-cd*mdot(XA,XB)*mdot(YA,YB)*trC)
                                    # T5: -A_{ab} d_m B^{an} d_n C^{bm},   T6: +A_{ab} d_m B^{am} d_n C^{bn}
                                    f5=pick(ctrDX(B,YC),nB)*pick(ctrDX(C,YB),nC); f6=pick(ctrDX(B,YB),nB)*pick(ctrDX(C,YC),nC)
                                    if f5!=0 or f6!=0: tot+=pre*mdot(XA,XB)*mdot(YA,XC)*(-f5+f6)
        total+=trunc(tot,W); tot=0
    return total
# ------------------------------------------------------------------ one-loop integration and Fourier transform
def Gt(al,be,n,r):
    if al<=0 or be<=0: return 0
    return sp.gamma(al+be-r-dd/2)*sp.gamma(dd/2-al+n-r)*sp.gamma(dd/2-be+r)/(2**r*sp.gamma(al)*sp.gamma(be)*sp.gamma(dd-al-be+n))
def pairings(vs,r):
    """sum over choices of r disjoint pairs among the vectors vs of prod (pair dots) * prod over the rest of (p.v)"""
    if r==0: return sp.Mul(*[sdot('p',v) if v!='p' else sp.Symbol('p2') for v in vs])
    if len(vs)<2*r: return 0
    v0=vs[0]; tot=0
    for i in range(1,len(vs)):
        d_=(sp.Symbol('p2') if (v0,vs[i])==('p','p') else sdot(v0,vs[i]))
        tot+=d_*pairings(vs[1:i]+vs[i+1:],r-1)
    # v0 unpaired
    tot+=(sp.Symbol('p2') if v0=='p' else sdot('p',v0))*pairings(vs[1:],r)
    return tot
def loop_k(expr,ext):
    """int_k of an expression polynomial in k.x (x in ext + ['p']), k.k, with powers of I_k = 1/k^2 and I_kp = 1/(k-p)^2.
       Returns an expression in p.x, p2, x.y with a factor (p2)^(d/2) written as the symbol P_half (power counted separately)."""
    p2=sp.Symbol('p2'); IK=sp.Symbol('I_k'); IKP=sp.Symbol('I_kp'); kk=sdot('k','k'); names=ext+['p']
    ksyms=[sdot('k',x) for x in names]
    P=sp.Poly(sp.expand(expr),*ksyms,kk,IK,IKP); tot=0
    for mon,c in P.terms():
        nv=mon[:len(names)]; nkk=mon[len(names)]; a=mon[-2]-nkk; b=mon[-1]
        vs=[]
        for x,m in zip(names,nv): vs+=[x]*m
        n=len(vs)
        for r in range(n//2+1):
            g=Gt(a,b,n,r)
            if g==0: continue
            tot+=c*g*p2**(r-a-b)*pairings(vs,r)          # times (p2)^(d/2) pi^(d/2)/(2 pi)^d  (added by the caller)
    return tot
def to_position(expr,ext,jets,dvec,Dn,delta=sp.Rational(1,10**40),prec=90,base=None,extra=1):
    """Fourier transform  int_p e^{-ip.d} (p2)^(d/2) expr(p)  ->  position space (d = y_a - y_b), evaluated for d -> 3.
       expr: polynomial in p.x (x in ext) and integer powers of p2.   (p2)^(-mu) -> D^(2mu-d)/f(2mu-d),   p.x -> i x.d/dd.
       The coefficients (Gamma functions of dd) are evaluated at dd = 3 + delta and converted to rationals; requires a finite limit."""
    p2=sp.Symbol('p2'); psyms=[sdot('p',x) for x in ext]; AL=sp.Symbol('AL')
    N=12; P=sp.Poly(sp.expand(sp.expand(expr)*p2**N),*psyms,p2); out=0
    multi=isinstance(delta,(tuple,list)); dvals=[3+dl for dl in (delta if multi else [delta])]     # several values of d - 3: for the Laurent expansion
    out=()
    for mon,c in P.terms():
        ep2=mon[-1]-N; mu=-(ep2+(dd/2 if base is None else base)); al=2*mu-dd      # the integrand carries (p2)^base * p2^ep2
        f=2**(al+dd)*sp.pi**(dd/2)*sp.gamma((al+dd)/2)/sp.gamma(-al/2)
        g=Dn**AL
        Dexpr=sp.sqrt(sum(x*x for x in dvec))
        def ddv(e_,x):   # x.d/dd acting on functions of dvec and Dn
            return sum(jets[x][i]*(sp.diff(e_,dvec[i])+sp.diff(e_,Dn)*dvec[i]/Dn) for i in range(3))
        for x,m in zip(ext,mon[:-1]):
            for _ in range(m): g=I*ddv(g,x)
        g=sp.expand(sp.powsimp(sp.expand(g/Dn**AL),force=True))
        al0=sp.nsimplify(al.subs(dd,3))
        # numeric coefficient: c(dd)/f(al) * polynomial in AL
        struct=list(dvec)+[Dn]+[z for v in jets.values() for z in v]
        for term in sp.Add.make_args(sp.expand(c*g)):
            cg,rest=term.as_independent(*struct)
            cf=(extra*cg/f).subs(AL,al).subs(CD,1/(dd-1)); nums=tuple(sp.N(cf.subs(dd,dval),prec) for dval in dvals)
            assert all(x.is_number for x in nums), ('non-numeric coefficient',cf.free_symbols)
            out+=((nums if multi else nums[0]),rest*Dn**al0),
    return out
def rationalize(terms,tol=sp.Float(10)**-25,maxden=10**6):
    """sum numerically equal structures and convert the coefficients to rationals (imaginary parts must vanish).
       A rational approximation within `tol` always exists, so the claim "the coefficient is rational" is only meaningful with a bound on the
       denominator: a denominator above maxden raises an error (use collect_real for coefficients that are not rational, e.g. containing pi^2)."""
    acc={}
    for num,rest in terms: acc[rest]=acc.get(rest,0)+num
    out=0
    for rest,num in acc.items():
        re_,im_=sp.re(num),sp.im(num)
        assert abs(im_)<1e-20*max(1,abs(re_)), ('imaginary part',num,rest)
        if abs(re_)<1e-22: continue
        q=sp.nsimplify(re_,rational=True,tolerance=tol)
        assert abs(sp.N(q,40)-re_)<1e-18*max(1,abs(re_)) and q.q<=maxden, ('not rational?',re_,rest)
        out+=q*rest
    return out
def collect_real(terms,digits=60):
    """sum numerically equal structures; the coefficients are kept as real floating-point numbers (imaginary parts must vanish)"""
    acc={}
    for num,rest in terms: acc[rest]=acc.get(rest,0)+num
    out=0
    for rest,num in acc.items():
        re_,im_=sp.re(num),sp.im(num)
        assert abs(im_)<1e-20*max(1,abs(re_)), ('imaginary part',num,rest)
        if abs(re_)>1e-22: out+=sp.Float(re_,digits)*rest
    return out
