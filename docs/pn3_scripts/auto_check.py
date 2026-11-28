"""Acceptance of the automatic engine auto.py on the static sectors: the values generated without any hand-written diagram or prefactor
must reproduce the static limits of the accepted results (read from the registry), with two truncations of the field where possible.
Usage: python3 auto_check.py"""
import sys, multiprocessing as mpc, sympy as sp, mpmath as mp
import auto, registry, g2
def run(a): 
    f,p1,p2=auto.static_sector(*a); return a,str(f),str(p1),str(p2)
def static(expr):
    """value * r^n of an accepted Lagrangian term for bodies at rest"""
    ex=sp.sympify(expr,locals={'D':g2.Dn}); ex=ex.subs({x:0 for x in ex.free_symbols if str(x)[0] in 'ab'})
    r=sp.sqrt(sum(x*x for x in g2.dvec)); pt={g2.dvec[0]:sp.Rational(3,7),g2.dvec[1]:-sp.Rational(2,5),g2.dvec[2]:sp.Rational(5,3)}
    val=ex.subs(g2.Dn,r).subs(pt); rv=r.subs(pt)
    return lambda npow: sp.nsimplify(val*rv**npow)
if __name__=='__main__':
    ref={(1,1):sp.Integer(1),                                                   # Newtonian term (definition of the normalization)
         (2,1):static(registry.load('g2_m2m1')['FINITE']['2'])(2),
         (3,1):static(registry.load('onebody')['SECTOR']['3,4']['finite'])(3),
         (2,2):static(registry.load('g3_m2m2')['L4'])(3)}
    ref[(4,1)]=sp.Rational(-3,8)                                                 # single-body metric, onebody_static.py 4 (section 9.9)
    jobs=[(1,1,1),(2,1,1),(2,1,2),(3,1,2),(2,2,2),(4,1,2),(3,2,2),(2,3,2)]
    with mpc.Pool(4) as pool: res=pool.map(run,jobs)
    checks=[]; data={}; val={}
    for (Na,Nb,kmax),f,p1,p2 in res:
        f,p1,p2=mp.mpf(f),mp.mpf(p1),mp.mpf(p2); val[(Na,Nb,kmax)]=f; data[f'{Na},{Nb},kmax={kmax}']=mp.nstr(f,30); nopole=abs(p1)<1e-20 and abs(p2)<1e-20
        if (Na,Nb) in ref:
            r=ref[(Na,Nb)]; ok=abs(f-mp.mpf(r.p)/mp.mpf(r.q))<1e-20 and nopole
            name=f'G^{Na+Nb-1} m_a^{Na} m_b^{Nb}, fields up to h_{kmax}: {mp.nstr(f,15)} (accepted value {r})'
        else:
            ok=nopole; name=f'G^{Na+Nb-1} m_a^{Na} m_b^{Nb}, fields up to h_{kmax}: {mp.nstr(f,15)}, no pole'
        print(('PASS  ' if ok else 'FAIL  ')+name,flush=True); checks.append((name,ok,'poles %s, %s'%(mp.nstr(p1,3),mp.nstr(p2,3))))
    sym=abs(val[(3,2,2)]-val[(2,3,2)]); ok=sym<1e-20; name='exchange symmetry: G^4 m_a^3 m_b^2 = G^4 m_a^2 m_b^3'
    print(('PASS  ' if ok else 'FAIL  ')+name,flush=True); checks.append((name,ok,'difference %s'%mp.nstr(sym,3)))
    try:
        registry.register('auto_static',data,checks,['auto.py','ibp.py','auto_check.py','accepted/g2_m2m1.json','accepted/onebody.json','accepted/g3_m2m2.json'],'auto_check.py',
                          'static sectors from the automatic engine (generated vertices and diagrams, integration-by-parts reduction for any number of loops)')
        print('registered: accepted/auto_static.json')
    except registry.Rejected as e: print('REJECTED:',e); sys.exit(1)
