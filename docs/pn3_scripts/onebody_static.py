"""Static sectors G^n m_a^n m_b (both bodies at rest) from the single-body metric, with enough explicit extra dimensions K to fix
the polynomial dependence on K.  Expected from the Schwarzschild metric in harmonic coordinates, g_00 = -(r-M)/(r+M):
   L_b/m_b = -c^2 sqrt((1-u)/(1+u)) = -c^2 (1 - u + u^2/2 - u^3/2 + 3u^4/8 - ...),  u = G m_a/(c^2 r).
Usage: python3 onebody_static.py NG Kmax"""
import sys, time, sympy as sp
import onebody as ob
ob.set_static()
import onebody_eval as oe
def num(p):
    if p==0: return sp.Integer(0)
    return sp.Rational(p.as_expr().subs({sp.Symbol('d0'):sp.Rational(3,5),sp.Symbol('d1'):sp.Rational(4,5),sp.Symbol('d2'):0,sp.Symbol('Di'):1}))     # exact (D = 1)
NG=int(sys.argv[1]); Kmax=int(sys.argv[2]); vals=[]; t0=time.time()
for K in range(Kmax+1):
    L=oe.lagrangian(K,NG,2*NG,log=lambda *a: None)
    vals.append({n:{m:num(c) for m,c in L.get((n,2*n-2),{}).items()} for n in range(1,NG+1)}); print('K=%d  %.0fs'%(K,time.time()-t0),flush=True)
x=sp.Symbol('x')
for n in range(1,NG+1):
    # Newton interpolation in K for each power of ep, then K -> ep
    tot={}
    for m in range(oe.LO,oe.HI+1):
        cur=[v[n].get(m,0) for v in vals]; diffs=[]
        while cur: diffs.append(cur[0]); cur=[cur[i+1]-cur[i] for i in range(len(cur)-1)]
        deg=max([j for j,dj in enumerate(diffs) if dj!=0],default=-1)
        if m<=0 and deg>=0: print(f'  n={n}, power ep^{m}: degree in K = {deg}'+('  (NOT RESOLVED: raise Kmax)' if deg==Kmax else ''))
        for j,dj in enumerate(diffs):
            if dj==0: continue
            poly=sp.Poly(sp.expand_func(sp.binomial(x,j)),x) if j else sp.Poly(1,x)
            for (pw,),cf in poly.terms(): tot[m+pw]=tot.get(m+pw,0)+dj*cf
    print(f'G^{n} m_a^{n} m_b / r^{n}:  finite part = {tot.get(0,0)},  1/ep: {tot.get(-1,0)},  1/ep^2: {tot.get(-2,0)}',flush=True)
