"""How the 1/ep pole of the O(G^2) pair term at 3PN is assembled (docs/fokker_3pn.md section 8.8).
For each class of terms -- PN weight of the vertex monomial and the orders (k_a, k_a', k_b) of the three potentials
(leg of order k = term d_t^(2k)[.. r^(2k-1)] of the time-symmetric potential) -- the residue is reduced, modulo total time
derivatives, to  c1 a_a^2 + c2 a_a.a_b + c3 a_b^2  (read off from its Euler-Lagrange expression).
Also prints the table of the scalar integrals with poles."""
import sympy as sp, time, sys
from collections import defaultdict
import g2, g2d
from g2d import leg, dpow, ck, lmul, Iint_d, parse, wt, NLO, ep
A,B,dvec=g2.A,g2.B,g2.dvec
def canonical(expr):
    """(c1,c2,c3) with expr = c1 a_a^2 + c2 a_a.a_b + c3 a_b^2 + total derivative  (expr: quadratic form in the jets, D^0)"""
    ex=expr.subs({dvec[i]:A[0][i]-B[0][i] for i in range(3)})
    def Dt(e_): return sum(sp.diff(e_,J[n][i])*J[n+1][i] for J in (A,B) for n in range(g2.NJ) for i in range(3))
    def EL(J):
        tot=0
        for n in range(5):
            t=sp.diff(ex,J[n][0])
            for _ in range(n): t=-Dt(t)
            tot+=t
        return sp.expand(tot)
    Ea,Eb=EL(A),EL(B)
    c1=Ea.coeff(A[4][0])/2; c2=Ea.coeff(B[4][0]); c3=Eb.coeff(B[4][0])/2
    assert sp.expand(Ea-2*c1*A[4][0]-c2*B[4][0])==0 and sp.expand(Eb-c2*A[4][0]-2*c3*B[4][0])==0
    return c1,c2,c3
if __name__=='__main__':
    NMAX=10; V=g2d.vertex3(NMAX); res=defaultdict(list)
    for cl,k,u,d1,d2 in V:
        legs=[parse(u),parse(d1),parse(d2)]
        for ib in range(3):
            kb=legs[ib]; ka=[legs[j] for j in range(3) if j!=ib]
            wb=wt(kb[0],kb[1])+(1 if kb[2]==0 else 0); wa=sum(wt(x[0],x[1])+(1 if x[2]==0 else 0) for x in ka)
            if wa+wb>NMAX: continue
            l1=leg('a',*ka[0],NMAX-wb); l2=leg('a',*ka[1],NMAX-wb); lb=leg('b',*kb,NMAX-wa)
            for (e1,k1,N1),c1 in l1.items():
                for (e2,k2,N2),c2 in l2.items():
                    for (eb,k3,N3),c3 in lb.items():
                        if e1+e2+eb!=NMAX: continue
                        num0=lmul(lmul(cl,ck(k3)),lmul(ck(k1),ck(k2)))
                        for (g1,M1),r1 in dpow(k1,N1).items():
                            for (g2_,M2),r2 in dpow(k2,N2).items():
                                M=tuple(x+y for x,y in zip(M1,M2)); num1=lmul(num0,lmul(r1,r2))
                                for (q,Mp),Li in Iint_d(M,g1+g2_,2*k3-1,N3).items():
                                    c_=lmul(num1,Li).get(-1,0)
                                    if c_!=0: res[(wa+wb,tuple(sorted((k1,k2))),k3)].append(c_*c1*c2*c3*sp.Mul(*[dvec[i]**Mp[i] for i in range(3)])*g2.Dn**q)
    pref=sp.Rational((-4)**3,32)/sp.pi          # ktilde = 1 + O(ep) does not change the residue
    tot=[0,0,0]
    print('| vertex weight | (k_a, k_a\') | k_b | c1 (a_a^2) | c2 (a_a.a_b) | c3 (a_b^2) |'); print('|---|---|---|---|---|---|')
    for key in sorted(res):
        ex=sp.expand(pref*sp.Add(*res[key]))
        if ex==0: continue
        assert not ex.has(g2.Dn), 'residue is not of degree D^0'
        c=canonical(ex); tot=[x+y for x,y in zip(tot,c)]
        print(f'| {key[0]} | {key[1]} | {key[2]} | {c[0]} | {c[1]} | {c[2]} |')
    print(f'| sum | | | {tot[0]} | {tot[1]} | {tot[2]} |')
    print('\nscalar integrals  int d^dx r_a^(g-2ep) r_b^(s-ep) = R(g,s) D^(g+s+3-2ep)  with a pole:')
    for g in range(-8,7,2):
        for s in (-1,1,3,5):
            L=g2d.Rser(g,s)
            if -1 in L: print(f'  g={g:3d}, s={s:2d}:  R = ({L[-1]})/ep + ({L.get(0,0)}) + O(ep)')
