"""Detection power of the checks (docs/fokker_3pn.md section 14).

Every check is a linear functional of the Lagrangian.  For a sector (power of G, masses, PN order) the space of candidate terms is spanned by
all rotation-invariant monomials s_i of the right dimension and weight; a wrong coefficient is a perturbation L -> L + sum theta_i s_i.
For each check C the matrix C(s_i) is evaluated at random points; its kernel is the set of perturbations the check cannot see.
Total derivatives are in every kernel and are harmless (kernel of the off-shell Euler-Lagrange map), so

      undetected physical dimension of C = rank(off-shell EL) - rank(C).

Checks:
  boost      Lorentz-boost invariance at the same order:        s -> EL(delta_Gal s)                     (boost_check.py)
  boost+1    ... and at the next order:                         s -> EL(delta_1 s)                       (only if the next order is available)
  testmass   test-mass limit (m_a^n m_b sectors):               s -> EL_b(s) on jets with uniform motion of a
  eom        equations of motion, same order in G:              s -> EL(s) on jets with zero accelerations
  eom+1      equations of motion, next order in G:              s -> dEL(s)[jets of the Newtonian solution]
Usage: python3 detect.py"""
import itertools, numpy as np, sympy as sp, jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
from jax.experimental import jet
import g2
from g2_check import ELgen
from boost_check import variation
Dn=g2.Dn; nvec=[g2.dvec[i]/Dn for i in range(3)]
VEC={'n':(0,nvec),'va':(1,g2.A[1]),'vb':(1,g2.B[1]),'aa':(2,g2.A[2]),'ab':(2,g2.B[2]),'ja':(3,g2.A[3]),'jb':(3,g2.B[3]),'sa':(4,g2.A[4]),'sb':(4,g2.B[4])}
def structures(W,g):
    """all monomials in the scalar products of n, v, a, ... with total weight W, times the power of r fixed by the dimension (G^g sector)"""
    names=[k for k in VEC if k!='n']; fac=[]
    for x in names: fac.append((VEC[x][0],('n',x)))
    for i,x in enumerate(names):
        for y_ in names[i:]: fac.append((VEC[x][0]+VEC[y_][0],(x,y_)))
    fac=[f for f in fac if f[0]<=W]; out=[]
    def rec(start,left,cur):
        if left==0: out.append(tuple(cur)); return
        for i in range(start,len(fac)):
            if fac[i][0]<=left: rec(i,left-fac[i][0],cur+[fac[i][1]])
    rec(0,W,[]); res=[]
    for mon in out:
        ex=sp.Integer(1); rp=-g
        for (x,y_) in mon:
            ex*=sum(p*q for p,q in zip(VEC[x][1],VEC[y_][1])); rp+=max(VEC[x][0]-1,0)+max(VEC[y_][0]-1,0)
        res.append((('*'.join('(%s.%s)'%f for f in mon) or '1')+'/r^%d'%(-rp),ex*Dn**rp))
    return res
SWAP={**{g2.A[k][i]:g2.B[k][i] for k in range(1,5) for i in range(3)},**{g2.B[k][i]:g2.A[k][i] for k in range(1,5) for i in range(3)},**{g2.dvec[i]:-g2.dvec[i] for i in range(3)}}
def analyse(name,W,g,p,q,next_order,rng,npts=16,only=None):
    """only: list of (name, expression) to probe instead of the full basis; prints the size of every check on each of them"""
    S=structures(W,g) if only is None else only; sym=(p==q)
    if sym:      # exchange-symmetric sector: symmetrized structures, duplicates removed
        seen={}; 
        for nm,ex in S:
            exs=sp.expand(ex+ex.subs(SWAP,simultaneous=True)); key=sp.srepr(exs)
            if exs!=0 and key not in seen: seen[key]=(nm+' + (a<->b)',exs/2)
        S=list(seen.values())
    ns=len(S); K=max([1]+[k for k in range(1,5) if any(ex.has(*g2.A[k]) or ex.has(*g2.B[k]) for _,ex in S)])
    d=[g2.A[0][i]-g2.B[0][i] for i in range(3)]
    args=[[g2.A[n][i] for n in range(K+2) for i in range(3)],[g2.B[n][i] for n in range(K+2) for i in range(3)]]
    T=2*K+4; wv=jnp.asarray(rng.normal(size=3))
    def lagr(ex):
        """Lagrangian function (J, m) of one structure (both mass assignments unless the sector is exchange-symmetric)"""
        f=sp.lambdify(args,ex.subs(Dn,sp.sqrt(sum(x*x for x in g2.dvec))).subs({g2.dvec[i]:d[i] for i in range(3)}),modules='jax',cse=True)
        P=lambda Ja,Jb: f(Ja[:K+2].reshape(-1),Jb[:K+2].reshape(-1))
        one=lambda J,m: m[0]**p*m[1]**q*P(J[:,:3],J[:,3:])                  # a single assignment (heavy body = first): used by the test-mass limit
        if sym: return one,one
        return (lambda J,m: m[0]**p*m[1]**q*P(J[:,:3],J[:,3:])+m[1]**p*m[0]**q*P(J[:,3:],J[:,:3])),one
    def W1(J,m):
        def newton(y):
            dd_=y[:3]-y[3:]; r=jnp.sqrt(dd_@dd_); return jnp.concatenate([-m[1]*dd_/r**3,m[0]*dd_/r**3])
        y,v=J[0],J[1]; pr,ser=jet.jet(lambda tau: newton(y+v*tau),(0.0,),((1.0,)+(0.0,)*(T-4),))
        return jnp.zeros((T,6)).at[2:].set(jnp.stack([pr]+list(ser)))
    flat=lambda J: jnp.zeros((T,6)).at[:2].set(J[:2])
    tm=lambda J: J.at[2:,:3].set(0.0)
    checks={'offshell':lambda L,L1,J,W: ELgen(L,K)(J),
            'boost':lambda L,L1,J,W: ELgen(variation(None,L,wv),K)(J),
            'eom':lambda L,L1,J,W: ELgen(L,K)(flat(J)),
            'eom+1':lambda L,L1,J,W: jax.jvp(ELgen(L,K),(flat(J),),(W,))[1]}
    if next_order: checks['boost+1']=lambda L,L1,J,W: ELgen(variation(L,lambda J_: 0.0*J_[0,0],wv),K+1)(J)
    if q==1 and p>1: checks['testmass']=lambda L,L1,J,W: ELgen(L1,K)(tm(J))[3:]        # only the term m_a^p m_b, equation of the light body
    # every point has its own masses: a kernel that exists only for one mass ratio is not counted as undetected
    pts=jnp.asarray(rng.normal(size=(npts,T,6))); ms=jnp.asarray(rng.uniform(0.3,2.5,size=(npts,2))); Wp=jnp.stack([W1(J,m_) for J,m_ in zip(pts,ms)])
    big=jnp.asarray(rng.normal(size=(3*ns+8,T,6))); mbig=jnp.asarray(rng.uniform(0.3,2.5,size=(3*ns+8,2)))
    M={cn:[] for cn in checks}; vals=[]
    for _,ex in S:          # one structure at a time; the points are batched (no compilation: the functions are evaluated only once)
        Lm,Lone=lagr(ex); vals.append(np.asarray(jax.vmap(Lm)(big,mbig)))
        for cn,cf in checks.items(): M[cn].append(np.asarray(jax.vmap(lambda J,W,m_: cf(lambda J_: Lm(J_,m_),lambda J_: Lone(J_,m_),J,W))(pts,Wp,ms)).reshape(-1))
    M={cn:np.stack(cols,axis=1) for cn,cols in M.items()}
    if only is not None:
        for i,(nm,_) in enumerate(S): print(f'   {nm}: '+', '.join(f'{cn} {np.abs(M[cn][:,i]).max():.1e}' for cn in M),flush=True)
        return M
    def rank(A):
        s=np.linalg.svd(A,compute_uv=False); return int((s>1e-9*s[0]).sum()) if s[0]>0 else 0
    n_ind=rank(np.stack(vals,axis=1)); r_off=rank(M['offshell']); row={'structures':n_ind,'total derivatives':n_ind-r_off,'physical':r_off}
    groups={'boost':['boost']+(['boost+1'] if 'boost+1' in M else []),'testmass':['testmass'] if 'testmass' in M else [],'eom':['eom','eom+1']}
    und={}
    for gn,cl in groups.items():
        if cl: und[gn]=r_off-rank(np.concatenate([M[c] for c in cl],axis=0))
    allc=[c for cl in groups.values() for c in cl]; und['all']=r_off-rank(np.concatenate([M[c] for c in allc],axis=0))
    und['all without eom']=r_off-rank(np.concatenate([M[c] for c in allc if not c.startswith('eom')],axis=0)) if any(not c.startswith('eom') for c in allc) else r_off
    print(f'{name}: {n_ind} independent structures, {n_ind-r_off} total derivatives, {r_off} physical directions;  undetected: '+', '.join(f'{k} {v_}' for k,v_ in und.items()),flush=True)
    return row,und
def transverse():
    """products of the accelerations transverse to n: they vanish quadratically on the Newtonian solution (double-zero terms)"""
    dot=lambda x,y_: sum(p_*q_ for p_,q_ in zip(x,y_)); aa,ab=g2.A[2],g2.B[2]
    tr=lambda x,y_: dot(x,y_)-dot(nvec,x)*dot(nvec,y_)
    return [('a_a_perp^2',tr(aa,aa)),('a_a_perp.a_b_perp',tr(aa,ab)),('a_b_perp^2',tr(ab,ab))]
if __name__=='__main__':
    import sys
    rng=np.random.default_rng(3)
    if len(sys.argv)>1 and sys.argv[1]=='transverse':
        print('G^2 m_a^2 m_b, 3PN: size of each check on the transverse-acceleration terms'); analyse('probe',4,2,2,1,False,rng,only=transverse()); sys.exit()
    #         name                          W  g  p  q  next order available
    for a in (('G^2 m_a^2 m_b, 1PN',         0, 2, 2, 1, True),
              ('G^2 m_a^2 m_b, 2PN',         2, 2, 2, 1, True),
              ('G^3 m_a^3 m_b, 2PN',         0, 3, 3, 1, True),
              ('G^3 m_a^2 m_b^2, 2PN',       0, 3, 2, 2, True),
              ('G^3 m_a^3 m_b, 3PN',         2, 3, 3, 1, False),
              ('G^3 m_a^2 m_b^2, 3PN',       2, 3, 2, 2, False),
              ('G^2 m_a^2 m_b, 3PN',         4, 2, 2, 1, False)):
        analyse(*a,rng)
