"""Third derivation of the O(G^2) pair terms (coefficient of G^2 m_a^2 m_b), in momentum space with feyn.py:
cubic vertex with two potentials of a and one of b (one-loop integral), plus the quadratic world-line coupling of b.
Compared with g2d.py through 2PN (generalized Euler-Lagrange expressions).   Usage: python3 feyn_g2.py W   (W = 0: 1PN, W = 2: 2PN)"""
import sys, sympy as sp, numpy as np, jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
import feyn as F, g2
from feyn import w, I, dd, sdot, mdot, Vec, Leg, trunc
W=int(sys.argv[1]) if len(sys.argv)>1 else 2
cd=F.CD; ext=['va','vb','aa','ab']; p2=sp.Symbol('p2')
jets={'va':g2.A[1],'aa':g2.A[2],'vb':g2.B[1],'ab':g2.B[2]}
def momenta(ex):
    """k' = p - k,  q = -p;  products of momenta in terms of k.x, p.x, k.k, k.p, p2"""
    sub={}
    for s_ in ex.free_symbols:
        n=str(s_)
        if n=='I_q': sub[s_]=1/p2
        if '.' not in n: continue
        a,b=n.split('.')
        def lin(x): return {'kp':[(1,'p'),(-1,'k')],'q':[(-1,'p')]}.get(x,[(1,x)])
        val=0
        for c1,x in lin(a):
            for c2,y in lin(b): val+=c1*c2*(p2 if (x,y)==('p','p') else sdot(x,y))
        sub[s_]=val
    return sp.expand(ex.subs(sub,simultaneous=True))
def externals(ex):
    dot=lambda x,y: sum(p*q for p,q in zip(jets[x],jets[y]))
    return ex.subs({sdot(x,y):dot(x,y) for x in ext for y in ext})
la=Leg('a','k',W); la2=Leg('a','kp',W); lb=Leg('b','q',W)
la2.IK=sp.Symbol('I_kp')
cub=F.F3(la,la2,lb,W,cd)+F.F3(la,lb,la2,W,cd)+F.F3(lb,la,la2,W,cd)
cub=momenta(cub); print('cubic integrand: %d terms'%len(sp.Add.make_args(cub)),flush=True)
# world-line coupling of b, quadratic in h:  L2 = -[gam Q2/2 - gam^3 Q1^2/8]
Ub=Vec(1,{'vb':w}); u=mdot(Ub,Ub); x_=sp.Symbol('x')
gam=lambda pw: trunc(sp.series((1-x_)**sp.Rational(-pw,2),x_,0,W//2+2).removeO().subs(x_,w**2*sdot('vb','vb')),W)
sea=0
for c1,X0,Y0 in la.tens(0):
    for c2,Xp0,Yp0 in la2.tens(0):
        acc=0
        for X,Y in ((X0,Y0),(Y0,X0)):
            for Xp,Yp in ((Xp0,Yp0),(Yp0,Xp0)):
                hUU=mdot(X,Ub)*mdot(Y,Ub); hpUU=mdot(Xp,Ub)*mdot(Yp,Ub); t1=mdot(X,Y); t1p=mdot(Xp,Yp)
                hhp=mdot(Ub,X)*mdot(Y,Xp)*mdot(Yp,Ub); trhh=mdot(X,Xp)*mdot(Y,Yp)
                Q2=-(2*hhp-cd*(t1*hpUU+t1p*hUU)+u*(-cd*trhh+cd**2*t1*t1p))/2          # q2(h,h'), Q2[h] = q2(h,h)
                Q1=hUU-cd*u*t1; Q1p=hpUU-cd*u*t1p
                acc+=(-(gam(1)*Q2/2-gam(3)*Q1*Q1p/8))/4
        sea+=trunc(c1*c2*acc,W)
sea=momenta(trunc(sea,W)); print('world-line integrand: %d terms'%len(sp.Add.make_args(sea)),flush=True)
pref_loop=sp.pi**(dd/2)/(2*sp.pi)**dd
if len(sys.argv)>2 and sys.argv[2]=='parts':
    # compare the two parts separately with the three-dimensional position-space computation (g2.py)
    import random
    ref_sea=g2.seagull(6+W); res3=g2.cubic(6+W,log=lambda *a: None); ref_cub,_=g2.to_expr(res3,6+W)
    random.seed(1); syms=list(g2.dvec)+[z for v in jets.values() for z in v]
    pt={s_:sp.Rational(random.randint(1,9),random.randint(2,5)) for s_ in syms}; pt[g2.Dn]=sp.sqrt(sum(pt[x]**2 for x in g2.dvec))
    for name,ex,ref in (('world-line part',16*pref_loop*F.loop_k(sea,ext),ref_sea.coeff(g2.e,2+W)),('cubic part',sp.Rational(-64,32)/sp.pi*pref_loop*F.loop_k(cub,ext),ref_cub.get(2+W,0))):
        new=F.rationalize(F.to_position(externals(sp.expand(ex).coeff(w,W)),ext,jets,g2.dvec,g2.Dn))
        print(name,': momentum space',sp.N(new.subs(pt),15),'  position space (g2.py)',sp.N(ref.subs(pt),15))
    sys.exit()

total=pref_loop*(sp.Rational(-64,32)/sp.pi*F.loop_k(cub,ext)+16*F.loop_k(sea,ext))
res={}
for order in range(0,W+1,2):
    ex=sp.expand(total).coeff(w,order)
    ex=externals(ex)
    terms=F.to_position(ex,ext,jets,g2.dvec,g2.Dn)
    res[order]=F.rationalize(terms); print('relative order w^%d: %d terms'%(order,len(sp.Add.make_args(res[order]))),flush=True)
print('1PN:',sp.simplify(res[0].subs(g2.Dn,sp.sqrt(sum(x*x for x in g2.dvec)))))
if W>=2:
    import g2_pair_data as data
    from g2_check import ELgen, highest
    from onebody_check import fn
    ref=sp.sympify(data.FINITE[4],locals={'D':g2.Dn}); new=res[2]
    K=max(highest(new),highest(ref),1); rng=np.random.default_rng(2)
    for _ in range(2):
        J=jnp.asarray(rng.normal(size=(2*K+1,6)))
        En=ELgen(fn(new,K),K)(J); Er=ELgen(fn(ref,K),K)(J)
        print(f'2PN: max |EL(momentum space) - EL(g2d)| = {float(jnp.abs(En-Er).max()):.1e}   (scale {float(jnp.abs(Er).max()):.1e})')
