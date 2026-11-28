"""Check of the Fokker Lagrangian through 3PN against the two-body equations of motion of Blanchet, Living Rev. Relativ.
(arXiv:1310.1528v6) eq. (339), at any order G^K (docs/fokker_3pn.md sections 14, 17).

The solution y(t) = y0 + v0 t + sum_km G^k x^m y_km(t) of eq. (339) (x = 1/c^2) is generated perturbatively:
     y_KM'' = coefficient of s^K x^M of  sum_kn s^k x^n a_kn(y0 + v0 t + sum s^j x^m y_jm, v0 + sum s^j x^m y_jm')
(nested derivatives with respect to the formal variables s and x, Taylor mode in t).  The coefficient functions a_kn are obtained from the
single transcription sims/two_body/lrr339.py evaluated on symbols.  With on-shell jets J = J0 + sum G^k x^m W_km the coefficient of G^K x^N of
the generalized Euler-Lagrange expression is
     R_KN = - sum_j M_j a_K,N-j + sum_{k',n} sum_{multisets {(k_i,m_i)}: sum k_i = K-k', sum m_i = N-n}  d^r E_k'n(J0)[W_k1m1, ..., W_krmr] / prod(mult!),
and must vanish.  Dimensional regularization and the shift of the world-lines (section 14): the pole parts must cancel; in the
finite part the poles multiply the O(ep) part of the on-shell jets (Newtonian acceleration a^N (1 + ep (c0 - ln r)), c0 = 3/2).  The only
unknown constants are beta_1, beta_2 of the shift (they correspond to the gauge constants r'_a of eq. (339)): fitted at G^3, kept fixed at G^4.
Usage: python3 eom_check.py K [rp0 [seed [m1 m2]]]"""
import sys, os, time, itertools, math, numpy as np, sympy as sp, jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
HERE=os.path.dirname(os.path.abspath(__file__))
import g2, pm1, registry
from g2_check import ELgen, highest
load=lambda s_: sp.sympify(s_,locals={'D':g2.Dn})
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
import g2_pair_data as gd, onebody_data as od
import onshell as osh
T=osh.T
def _onshell_worker(args):
    y,v,m,rp0=args; W,Weps,a=osh.onshell(jnp.asarray(y),jnp.asarray(v),jnp.asarray(m),rp0,lambda *z: None)
    out={'W_%d_%d'%k:np.asarray(x_) for k,x_ in W.items()}; out.update({'E_%s_%d'%(t,k):np.asarray(x_) for t,dct in Weps.items() for k,x_ in dct.items()})
    out.update({'a_%d_%d'%k:x_ for k,x_ in a.items()}); return out
def cached_onshell(y,v,m,rp0,say):
    """the on-shell jets are computed in a separate process (memory) and kept in a scratch file whose name is the hash of the inputs and of the
       code that produces them (the transcription and onshell.py)"""
    import hashlib, tempfile, multiprocessing as mpc
    hsh=hashlib.sha256()
    for fn in (os.path.join(HERE,'../../sims/two_body/lrr339.py'),os.path.join(HERE,'onshell.py')): hsh.update(open(fn,'rb').read())
    hsh.update(np.asarray(y).tobytes()+np.asarray(v).tobytes()+np.asarray(m).tobytes()+np.float64(rp0).tobytes())
    fn=os.path.join(os.environ.get('PN_CACHE',tempfile.gettempdir()),'onshell_'+hsh.hexdigest()[:24]+'.npz')
    if not os.path.exists(fn):
        with mpc.get_context('spawn').Pool(1) as pool: out=pool.map(_onshell_worker,[(np.asarray(y),np.asarray(v),np.asarray(m),rp0)])[0]
        np.savez(fn,**out); say('  on-shell jets computed')
    else: say('  on-shell jets read from the scratch file')
    z=np.load(fn); W={}; Weps={'c0':{},'log':{}}; a={}
    for key in z.files:
        p=key.split('_')
        if p[0]=='W': W[(int(p[1]),int(p[2]))]=jnp.asarray(z[key])
        elif p[0]=='E': Weps[p[1]][int(p[2])]=jnp.asarray(z[key])
        else: a[(int(p[1]),int(p[2]))]=z[key]
    return W,Weps,a
def multisets(Ktot,Ntot,rmax=3):
    """multisets of (k, m), k >= 1, m >= 0, with sum k = Ktot and sum m = Ntot; yields (list, product of multiplicity factorials)"""
    items=[(k,mx) for k in range(1,Ktot+1) for mx in range(Ntot+1)]
    for r in range(0,rmax+1):
        for ms in itertools.combinations_with_replacement(items,r):
            if sum(k for k,_ in ms)==Ktot and sum(mx for _,mx in ms)==Ntot:
                mult=1
                for it in set(ms): mult*=math.factorial(ms.count(it))
                yield list(ms),mult
C0=1.5      # O(ep) part of the Newtonian force in d dimensions: -grad of 2(d-2)/(d-1) ktilde G m_a m_b r^(2-d) = F_N [1 + ep (3/2 - ln(r qbar^(1/2)/l0))]
def main(K,rp0=1.0,seed=7,masses=(1.3,0.7),beta=None,verbose=True):
    m=np.array(masses); mj=jnp.asarray(m); mm=jnp.repeat(mj,3); rng=np.random.default_rng(seed)
    y=jnp.asarray(rng.normal(size=6)); v=jnp.asarray(rng.normal(size=6)*0.35)
    J0=jnp.zeros((T,6)).at[0].set(y).at[1].set(v); t0=time.time()
    say=(lambda *a: print(*a,' %.0fs'%(time.time()-t0),flush=True)) if verbose else (lambda *a: None)
    W,Weps,aref=cached_onshell(y,v,m,rp0,say)
    L0j=[lambda vv: jnp.sum(mm*vv**2)/2]+[(lambda k,c: lambda vv: jnp.sum(mj*c*jnp.stack([jnp.sum(vv[:3]**2),jnp.sum(vv[3:]**2)])**k))(k,c) for k,c in ((2,1/8),(3,1/16),(4,5/128))]
    Mj=[np.asarray(jax.hessian(f)(v)) for f in L0j]
    lnD=sp.log(g2.Dn); nA=[g2.dvec[i]/g2.Dn for i in range(3)]
    aa2=sum(x*x for x in g2.A[2]); nadot=sum(nA[i]*g2.A[2][i] for i in range(3))/g2.Dn**2
    res=registry.load('g3_m2m2'); L6=sum(sp.Float(c,40)*load(k) for k,c in res['L6_monomials'].items()); st=registry.load('auto_static')
    f34,p34=load(od.SECTOR[(3,4)]['finite']),load(od.SECTOR[(3,4)]['pole']); f36,p36=load(od.SECTOR[(3,6)]['finite']),load(od.SECTOR[(3,6)]['pole'])
    rat=lambda s_: sp.nsimplify(sp.Float(s_,30),rational=True,tolerance=1e-20)
    Lfin={(1,n):sector(pm1.L1PM(n),1,1,m,sym=True) for n in range(4)}
    for n in (1,2,3): Lfin[(2,n)]=sector(load(gd.FINITE[2*n])-2*load(gd.POLE[2*n])*lnD if gd.POLE.get(2*n,'0')!='0' else load(gd.FINITE[2*n]),2,1,m)
    Lfin[(3,2)]=add(sector(f34-3*p34*lnD,3,1,m),sector(load(res['L4']),2,2,m,sym=True))
    Lfin[(3,3)]=add(sector(f36-3*p36*lnD+sp.Rational(11,3)*nadot*lnD,3,1,m),sector(L6,2,2,m,sym=True))
    Lfin[(4,3)]=add(sector(rat(st['4,1,kmax=2'])/g2.Dn**4,4,1,m),sector(rat(st['3,2,kmax=2'])/g2.Dn**4,3,2,m))
    Lpole={(2,3):add(sector(load(gd.POLE[6]),2,1,m),sector(-sp.Rational(11,3)*aa2,3,0,m)),(3,3):add(sector(p36,3,1,m),sector(-sp.Rational(11,3)*nadot,3,1,m))}
    def one(expr,p,q,which):
        expr=sp.sympify(expr); Kd=highest(expr); P=lam2(expr,Kd)
        return ((lambda J: m[0]**p*m[1]**q*P(J[:,:3],J[:,3:])) if which==0 else (lambda J: m[1]**p*m[0]**q*P(J[:,3:],J[:,:3]))),Kd
    Lbeta=[{(2,3):one(-aa2,3,0,w),(3,3):one(-nadot,3,1,w)} for w in (0,1)]
    Lc0={(3,3):sector(-sp.Rational(11,3)*nadot,3,1,m)}
    cache={}
    def dE(LK,dirs):
        E=ELgen(LK[0],LK[1]); f=E
        for Wd in dirs: f=(lambda f_,Wd_: lambda J: jax.jvp(f_,(J,),(Wd_,))[1])(f,Wd)
        return np.asarray(f(J0))
    def resid(Ld,KK,N,tag):
        tot=np.zeros(6)
        for (k1,n),LK in Ld.items():
            if k1>KK or n>N: continue
            for ms,mult in multisets(KK-k1,N-n):
                key=(tag,k1,n,tuple(ms))
                if key not in cache: cache[key]=dE(LK,[W[t] for t in ms])
                tot=tot+cache[key]/mult
        return tot
    def resid_eps(Ld,KK,N,which):
        """d/d ep of the residual of the pole Lagrangian: one of the directions is replaced by its ep-derivative (x^0 jets only)"""
        tot=np.zeros(6)
        for (k1,n),LK in Ld.items():
            if k1>KK or n!=N: continue
            for ms,mult in multisets(KK-k1,0):
                for slot in range(len(ms)):
                    dirs=[W[t] for t in ms]; dirs[slot]=Weps[which][ms[slot][0]]
                    tot=tot+dE(LK,dirs)/mult
        return tot
    out={}
    for N in range(4):
        R=resid(Lfin,K,N,'fin')-sum(Mj[j]@aref[(K,N-j)] for j in range(N+1)); scale=max(np.abs(Mj[0]@aref[(K,N)]).max(),1e-300)
        say(f'  G^{K} x^{N}: finite terms')
        if N<3:
            out[N]=(np.abs(R).max(),scale); continue
        Rp=resid(Lpole,K,3,'pole'); R=R+resid_eps(Lpole,K,3,'log'); say('  pole terms')
        cb=[resid(Lbeta[0],K,3,'b0'),resid(Lbeta[1],K,3,'b1')]; cc=resid(Lc0,K,3,'c0')+resid_eps(Lpole,K,3,'c0')
        A3=np.stack(cb+[cc],axis=1); u3,_,rk3,sv3=np.linalg.lstsq(A3,-R,rcond=1e-10)              # diagnostic: all three constants free
        Rc=R+C0*cc; A2=np.stack(cb,axis=1)
        if beta is None: b,_,rk,_=np.linalg.lstsq(A2,-Rc,rcond=1e-10); nfree=int(rk)                 # c0 fixed, beta_1, beta_2 fitted
        else: b=np.asarray(beta); nfree=0                                                         # no free constant
        Rfin=Rc+A2@b
        out[N]=(np.abs(Rfin).max(),scale); out['pole']=(np.abs(Rp).max(),max(np.abs(c).max() for c in cb+[cc])); out['beta']=b; out['nfree']=nfree
        out['free_fit']=u3; out['free_rank']=int(rk3); out['nofit']=np.abs(R).max(); out['columns']=A3; out['R']=R
    return out
if __name__=='__main__':
    K=int(sys.argv[1]); rp0=float(sys.argv[2]) if len(sys.argv)>2 else 1.0; seed=int(sys.argv[3]) if len(sys.argv)>3 else 7
    masses=(float(sys.argv[4]),float(sys.argv[5])) if len(sys.argv)>5 else (1.3,0.7)
    tagf=lambda k: 'check_eom_G%d_rp%s_seed%d_m%s_%s'%(k,str(rp0).replace('.','p'),seed,str(masses[0]).replace('.','p'),str(masses[1]).replace('.','p'))
    beta=None
    if K>=4: beta=registry.load(tagf(3))['beta']             # the shift constants are those determined at G^3 (same configuration): no free constant
    print(f'G^{K}: r\' = {rp0}, seed {seed}, masses {masses}'+('' if beta is None else f', shift constants from G^3: {beta}'))
    o=main(K,rp0,seed,masses,beta)
    for N in range(4): print(f'G^{K} c^-{2*N}: residual {o[N][0]:.1e}   (scale of the reference term M a: {o[N][1]:.1e})'+(f'   [{o["nfree"]} fitted constants]' if N==3 else ''))
    print(f'pole part at 3PN: residual {o["pole"][0]:.1e}   (scale {o["pole"][1]:.1e});   3PN residual without the shift constants: {o["nofit"]:.1e}')
    b=o['beta']; lit=11/3*(-2*np.log(rp0)-327/1540)
    print(f'shift constants beta_a = {b[0]:.12f}, {b[1]:.12f};   (11/3)[-2 ln r\' - 327/1540] = {lit:.12f}')
    u=o['free_fit']; print(f'diagnostic fit with beta_1, beta_2, c0 all free: rank {o["free_rank"]}, c0 = {u[2]:.10f}, m_1^2 beta_1 - m_2^2 beta_2 = {masses[0]**2*u[0]-masses[1]**2*u[1]:.10f} (with the constants used: {masses[0]**2*b[0]-masses[1]**2*b[1]:.10f})')
    crit=lambda N: o[N][0]<=1e-8*max(o[N][1],1e-3)
    checks=[(f'O(G^{K}) residual at c^-{2*N}',crit(N),'%.1e, scale %.1e'%o[N]) for N in range(4)]+[('pole part cancels',o['pole'][0]<=1e-8*o['pole'][1],'%.1e, scale %.1e'%o['pole'])]
    if K==3: checks.append(('the two shift constants agree',abs(b[0]-b[1])<1e-8,'%.12f, %.12f'%(b[0],b[1])))
    try:
        registry.register(tagf(K),{'K':K,'rp0':rp0,'seed':seed,'masses':list(masses),'residuals':{str(N):[float(o[N][0]),float(o[N][1])] for N in range(4)},'pole':[float(x) for x in o['pole']],
                          'beta':[float(x) for x in b],'fitted_constants':o['nfree'],'free_fit':[float(x) for x in u],'free_rank':o['free_rank'],'unshifted_3PN_residual':float(o['nofit']),
                          'columns':[[float(x) for x in row] for row in o['columns']],'R':[float(x) for x in o['R']]},checks,
                          ['eom_check.py','onshell.py','../../sims/two_body/lrr339.py','pm1.py','g2_check.py','accepted/g2_m2m1.json','accepted/onebody.json','accepted/g3_m2m2.json','accepted/auto_static.json']+(['accepted/'+tagf(3)+'.json'] if K>=4 else []),
                          ' '.join(['eom_check.py']+sys.argv[1:]),'comparison with Living Review (arXiv:1310.1528v6) eq. (339)')
        print('registered: accepted/%s.json'%tagf(K))
    except registry.Rejected as e: print('REJECTED:',e)
