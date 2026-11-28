"""Check of the O(G^3) part of the Fokker Lagrangian through 3PN against the two-body equations of motion of
Blanchet, Living Rev. Relativ. (arXiv:1310.1528v6) eq. (339) (transcription: sims/two_body/lrr339.py).

Method (docs/fokker_3pn.md section 15): the solution a = G a1 + G^2 a2 + G^3 a3 of eq. (339) is substituted into the generalized
Euler-Lagrange expression E = E0 + G E1 + G^2 E2 + G^3 E3.  With on-shell jets J(G) = J0 + G W1 + G^2 W2 (J0 = (y, v, 0, ...)) and
E0 = -M(v) a, the coefficient of G^3 is
   R = E3(J0) + dE2(J0)[W1] + dE1(J0)[W2] + (1/2) d^2E1(J0)[W1,W1] - M a3,
expanded in x = 1/c^2 (every object is a polynomial in x).  R must vanish at x^0 .. x^3.

Dimensional regularization (units l0/qbar^(1/2) = 1): L = FINITE + POLE (1/ep - n ln r) in the sectors with poles.  The world-lines
of eq. (339) are shifted, y_dr = y + xi_a, xi_a = G^2 m_a^2 x^3 kappa_a a_a, kappa_a = 11/(3 ep) + beta_a, which adds xi_a . E_a(Newtonian)
to the Lagrangian:  -kappa_a G^2 m_a^3 a_a^2 - kappa_a G^3 m_a^3 m_b (n.a_a)/r^2 [1 + ep (c0 - ln r)]  (Newtonian force in d dimensions).
The O(ep) part of the Newtonian acceleration, a^N [1 + ep (c0 - ln r)], multiplies the poles of the G^2 terms.  Hence
   pole part:   R_pole = EL(L3pole)(J0) + dEL(L2pole)[W1_0]                                   must vanish,
   finite part: R_fin  = (terms above with FINITE - n POLE ln r) + (11/3) EL(sum m_a^3 m_b (n.a_a) ln r / r^2)(J0)
                         + dEL(L2pole)[jets of -a^N ln r] + sum_a B_a R_a,     B_a = beta_a + (11/3) c0,
   R_a = EL(-m_a^3 m_b (n.a_a)/r^2)(J0) + dEL(-m_a^3 a_a^2)[W1_0].
The two constants B_a are the only unknowns (they correspond to the gauge constants r'_a of eq. (339)); they are fitted and all the
other components of R_fin must vanish.
Usage: python3 g3_eom_check.py [rp0 [seed [m1 m2]]]"""
import sys, json, os, time, hashlib, numpy as np, sympy as sp, jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
from jax.experimental import jet
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'../../sims/two_body'))
import lrr339; lrr339.np=jnp                      # the single transcription of eq. (339), evaluated with jax
import g2, pm1, registry
from g2_check import ELgen, highest
import g2_pair_data as gd, onebody_data as od
load=lambda s: sp.sympify(s,locals={'D':g2.Dn})
T=11
def lam2(expr,K):
    d=[g2.A[0][i]-g2.B[0][i] for i in range(3)]
    ex=sp.sympify(expr).subs(g2.Dn,sp.sqrt(sum(g2.dvec[i]**2 for i in range(3)))).subs({g2.dvec[i]:d[i] for i in range(3)})
    args=[[g2.A[n][i] for n in range(K+1) for i in range(3)],[g2.B[n][i] for n in range(K+1) for i in range(3)]]
    f=sp.lambdify(args,ex,modules='jax',cse=True)
    return lambda Ja,Jb: f(Ja[:K+1].reshape(-1),Jb[:K+1].reshape(-1))
def sector(expr,p,q,m,sym=False):
    """Lagrangian function J -> sum over the two assignments of m_a^p m_b^q expr(a,b)  (sym: expr is symmetric, counted once)"""
    expr=sp.sympify(expr); K=highest(expr); P=lam2(expr,K)
    if sym: return (lambda J: m[0]**p*m[1]**q*P(J[:,:3],J[:,3:])),K
    return (lambda J: m[0]**p*m[1]**q*P(J[:,:3],J[:,3:])+m[1]**p*m[0]**q*P(J[:,3:],J[:,:3])),K
def add(*LK):
    fs=[f for f,_ in LK]; return (lambda J: sum(f(J) for f in fs)),max(k for _,k in LK)
def EL(LK): return ELgen(LK[0],LK[1])
def main(rp0=1.0,seed=7,masses=(1.3,0.7),verbose=True):
    m=np.array(masses); mj=jnp.asarray(m); mm=jnp.repeat(mj,3); rng=np.random.default_rng(seed)
    y=jnp.asarray(rng.normal(size=6)); v=jnp.asarray(rng.normal(size=6)*0.35)
    J0=jnp.zeros((T,6)).at[0].set(y).at[1].set(v); t0=time.time()
    say=(lambda *a: print(*a,flush=True)) if verbose else (lambda *a: None)
    # ------------------------------------------------ reference accelerations: coefficient of G^k x^n of eq. (339)
    def acc(yy,vv,G,order):
        if order<0: return jnp.zeros(6)
        y1,y2,v1,v2=yy[:3],yy[3:],vv[:3],vv[3:]
        return jnp.concatenate([lrr339.acc1(y1,y2,v1,v2,m[0],m[1],G,1.0,order,rp0),lrr339.acc1(y2,y1,v2,v1,m[1],m[0],G,1.0,order,rp0)])
    gn=np.array([1.,2.,3.,4.]); Vinv=np.linalg.inv(np.vander(gn,5,increasing=True)[:,1:])       # a(g) = sum_{k=1..4} g^k a_k (exact polynomial)
    def aref(k,n):
        return lambda yy,vv: sum(Vinv[k-1,j]*(acc(yy,vv,g,n)-acc(yy,vv,g,n-1)) for j,g in enumerate(gn))
    NR=T-2
    def tjets(h):
        """rows 2.. of a jet array from h(tau) = second time derivative along the motion: derivatives of h at tau = 0 (Taylor-mode differentiation)"""
        p,ser=jet.jet(h,(0.0,),((1.0,)+(0.0,)*(NR-2),))
        return jnp.zeros((T,6)).at[2:].set(jnp.stack([p]+list(ser)))
    free=lambda f: (lambda tau: f(y+v*tau,v))
    W1=[tjets(free(aref(1,n))) for n in range(4)]
    def poly(W):
        """Taylor polynomial of the perturbation of the trajectory and of its velocity from the jet rows"""
        fac=[1.0]
        for k in range(1,T+1): fac.append(fac[-1]*k)
        return (lambda tau: sum(W[k]*tau**k/fac[k] for k in range(2,T))),(lambda tau: sum(W[k]*tau**(k-1)/fac[k-1] for k in range(2,T)))
    P1=[poly(W) for W in W1]
    def h2(n):      # second-order (G^2) acceleration along the motion: a2(free) + da1[y1, v1]
        def h(tau):
            val=aref(2,n)(y+v*tau,v)
            for n1 in range(n+1):
                val=val+jax.jvp(aref(1,n1),(y+v*tau,v),(P1[n-n1][0](tau),P1[n-n1][1](tau)))[1]
            return val
        return h
    W2=[tjets(h2(n)) for n in range(4)]
    def aN(yy,vv): return aref(1,0)(yy,vv)
    def aNlog(yy,vv):
        r=jnp.sqrt(jnp.sum((yy[:3]-yy[3:])**2)); return -jnp.log(r)*aN(yy,vv)
    W1log=tjets(free(aNlog))
    a3=[np.asarray(aref(3,n)(y,v)) for n in range(4)]
    say('  reference accelerations and on-shell jets  %.0fs'%(time.time()-t0))
    # ------------------------------------------------ mass matrix M = sum_j x^j M_j
    L0j=[lambda vv: jnp.sum(mm*vv**2)/2]+[(lambda k,c: lambda vv: jnp.sum(mj*c*jnp.stack([jnp.sum(vv[:3]**2),jnp.sum(vv[3:]**2)])**k))(k,c) for k,c in ((2,1/8),(3,1/16),(4,5/128))]
    Mj=[np.asarray(jax.hessian(f)(v)) for f in L0j]
    # ------------------------------------------------ Lagrangians
    lnD=sp.log(g2.Dn); nA=[g2.dvec[i]/g2.Dn for i in range(3)]
    L1=[sector(pm1.L1PM(n),1,1,m,sym=True) for n in range(4)]
    L2fin={n:sector(load(gd.FINITE[2*n])-2*load(gd.POLE[2*n])*lnD if gd.POLE.get(2*n,'0')!='0' else load(gd.FINITE[2*n]),2,1,m) for n in (1,2,3)}
    aa2=sum(x*x for x in g2.A[2]); nadot=sum(nA[i]*g2.A[2][i] for i in range(3))/g2.Dn**2          # a_a^2,  (n.a_a)/r^2
    S2=sector(-aa2,3,0,m); S3=sector(-nadot,3,1,m)                                                   # shift structures (coefficient kappa)
    L2pole=add(sector(load(gd.POLE[6]),2,1,m),sector(-sp.Rational(11,3)*aa2,3,0,m))
    res=registry.load('g3_m2m2')
    L6=sum(sp.Float(c,40)*load(k) for k,c in res['L6_monomials'].items())
    f34,p34=load(od.SECTOR[(3,4)]['finite']),load(od.SECTOR[(3,4)]['pole']); f36,p36=load(od.SECTOR[(3,6)]['finite']),load(od.SECTOR[(3,6)]['pole'])
    L3fin={2:add(sector(f34-3*p34*lnD,3,1,m),sector(load(res['L4']),2,2,m,sym=True)),
           3:add(sector(f36-3*p36*lnD+sp.Rational(11,3)*nadot*lnD,3,1,m),sector(L6,2,2,m,sym=True))}
    L3pole=add(sector(p36,3,1,m),sector(-sp.Rational(11,3)*nadot,3,1,m))
    # single-body shift structures (for the two unknown constants)
    def one(expr,p,q,which):
        expr=sp.sympify(expr); K=highest(expr); P=lam2(expr,K)
        return ((lambda J: m[0]**p*m[1]**q*P(J[:,:3],J[:,3:])) if which==0 else (lambda J: m[1]**p*m[0]**q*P(J[:,3:],J[:,:3]))),K
    # ------------------------------------------------ evaluations
    val=lambda LK: np.asarray(EL(LK)(J0))
    resp=lambda LK,W: np.asarray(jax.jvp(EL(LK),(J0,),(W,))[1])
    def resp2(LK,Wa,Wb):
        E=EL(LK); return np.asarray(jax.jvp(lambda J: jax.jvp(E,(J,),(Wa,))[1],(J0,),(Wb,))[1])
    out={}
    for N in range(4):
        R=-sum(Mj[j]@a3[N-j] for j in range(N+1)); scale=np.abs(Mj[0]@a3[N]).max()
        for n in range(N+1):
            R=R+resp(L1[n],W2[N-n])
            for m1 in range(N-n+1):
                R=R+0.5*resp2(L1[n],W1[m1],W1[N-n-m1])
        for n in range(1,N+1): R=R+resp(L2fin[n],W1[N-n])
        if N in L3fin: R=R+val(L3fin[N])
        say('  x^%d: fixed terms done  %.0fs'%(N,time.time()-t0))
        if N<3:
            out[N]=(np.abs(R).max(),scale); continue
        Rp=val(L3pole)+resp(L2pole,W1[0])
        R=R+resp(L2pole,W1log)
        Rb=[val(one(-nadot,3,1,w))+resp(one(-aa2,3,0,w),W1[0]) for w in (0,1)]
        A=np.stack(Rb,axis=1); B,*_=np.linalg.lstsq(A,-R,rcond=None); Rfit=R+A@B
        out[N]=(np.abs(Rfit).max(),scale); out['pole']=(np.abs(Rp).max(),np.abs(val(sector(p36,3,1,m))).max()); out['B']=B; out['nofit']=np.abs(R).max()
        out['R']=R; out['A']=A
    return out
if __name__=='__main__':
    rp0=float(sys.argv[1]) if len(sys.argv)>1 else 1.0; seed=int(sys.argv[2]) if len(sys.argv)>2 else 7
    masses=(float(sys.argv[3]),float(sys.argv[4])) if len(sys.argv)>4 else (1.3,0.7)
    print(f'r\' = {rp0}, seed {seed}, masses {masses}')
    o=main(rp0,seed,masses)
    for N in range(4): print(f'G^3 c^-{2*N}: residual {o[N][0]:.1e}   (scale of the reference term M a3: {o[N][1]:.1e})')
    print(f'pole part at 3PN: residual {o["pole"][0]:.1e}   (scale: EL of the G^3 pole term alone {o["pole"][1]:.1e})')
    print(f'3PN residual before fitting the two shift constants: {o["nofit"]:.1e}')
    ok3=o[3][0]<1e-9*o[3][1] and o[2][0]<1e-9*o[2][1] and o['pole'][0]<1e-9*o['pole'][1] and max(o[0][0],o[1][0])<1e-12
    Bc=[float(b_)+22/3*np.log(rp0) for b_ in o['B']]; okB=abs(Bc[0]-Bc[1])<1e-8
    checks=[('O(G^3) residuals at c^0, c^-2 vanish',max(o[0][0],o[1][0])<1e-12,'%.1e, %.1e'%(o[0][0],o[1][0])),
            ('O(G^3) residual at c^-4 (2PN)',o[2][0]<1e-9*o[2][1],'%.1e, scale %.1e'%o[2]),('O(G^3) residual at c^-6 (3PN) after fitting the two shift constants',o[3][0]<1e-9*o[3][1],'%.1e, scale %.1e'%o[3]),
            ('pole part cancels',o['pole'][0]<1e-9*o['pole'][1],'%.1e, scale %.1e'%o['pole']),('the two shift constants agree',okB,'B + (22/3) ln r\' = %.12f, %.12f'%tuple(Bc))]
    name='check_eom_G3_rp%s_seed%d_m%s_%s'%(str(rp0).replace('.','p'),seed,str(masses[0]).replace('.','p'),str(masses[1]).replace('.','p'))
    registry.register(name,{'rp0':rp0,'seed':seed,'masses':list(masses),'residuals':{str(N):[float(o[N][0]),float(o[N][1])] for N in range(4)},'pole':[float(x) for x in o['pole']],
                      'B':[float(b_) for b_ in o['B']],'unfitted_3PN_residual':float(o['nofit'])},checks,
                      ['g3_eom_check.py','../../sims/two_body/lrr339.py','pm1.py','g2_check.py','accepted/g2_m2m1.json','accepted/onebody.json','accepted/g3_m2m2.json'],' '.join(['g3_eom_check.py']+sys.argv[1:]),
                      'comparison with Living Review (arXiv:1310.1528v6) eq. (339)')
    print('registered: accepted/%s.json'%name)
    print(f'   B_a + (22/3) ln r\' = {o["B"][0]+22/3*np.log(rp0):.12f}, {o["B"][1]+22/3*np.log(rp0):.12f};   -(11/3)(3/2 + 327/1540) = {-11/3*(1.5+327/1540):.12f}')
