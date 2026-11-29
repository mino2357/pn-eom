"""Three-point integrals T(p,q,s) = int d^3x r_a^p r_b^q r_c^s for the G^2 three-body (m_a m_b m_c) sector at 3PN.
Closed forms T = -4 pi U(x, y, z),  x = r_bc, y = r_ab, z = r_ac,  U = P ln(r_ab + r_ac + r_bc) + Q  with P, Q polynomials,
obtained by solving exactly (rational arithmetic) the three Poisson equations
   Delta_{y_a} T(p+2,q,s) = (p+2)(p+3) T(p,q,s),   Delta_{y_b} r_b^{-1} = -4 pi delta  (and the same for c),
starting from Fock's T(-1,-1,-1) = -4 pi ln(r_ab + r_ac + r_bc).  The solutions are unique within the ansatz.
The infrared-divergent constant of T(-1,-1,-1) (a pole and a scheme constant in dimensional regularization) is set to 0;
it propagates into the others as a multiple of a polynomial in the y's (see docs/fokker_3pn.md, Sect. 19).
Usage: python3 tri3pt.py out.pkl        (a few seconds)   Check: tri3pt_check.py out.pkl
"""
import sympy as sp, time, sys
x,y,z=sp.symbols('x y z',positive=True); S=x+y+z; L=sp.Symbol('L')   # L stands for log(S)
def lap(f,which):
    # f is polynomial in x,y,z,L with L=log(S): dL/du = 1/S
    if which=='a': u,w,o=y,z,x
    if which=='b': u,w,o=y,x,z
    if which=='c': u,w,o=z,x,y
    def d(g,v): return sp.diff(g,v)+sp.diff(g,L)/S
    cos=(u**2+w**2-o**2)/(2*u*w)
    return d(d(f,u),u)+2/u*d(f,u)+d(d(f,w),w)+2/w*d(f,w)+2*cos*d(d(f,u),w)
def solve(deg,targets,tag):
    t0=time.time()
    mons=[x**i*y**j*z**k for i in range(deg+1) for j in range(deg+1) for k in range(deg+1) if i+j+k==deg]
    P=sp.symbols(tag+'p0:%d'%len(mons)); Q=sp.symbols(tag+'q0:%d'%len(mons))
    U=sum(p*m for p,m in zip(P,mons))*L+sum(q*m for q,m in zip(Q,mons))
    eqs=[]
    for w,t in targets.items():
        E=sp.expand(lap(U,w)-t)
        for part in (E.coeff(L,1),E.coeff(L,0)):
            num=sp.numer(sp.together(part))
            eqs+=sp.Poly(sp.expand(num),x,y,z).coeffs()
    sol=sp.solve(eqs,list(P)+list(Q),dict=True)
    assert sol, 'no solution'
    Us=sp.expand(U.subs(sol[0]))
    free=[s for s in Us.free_symbols if str(s).startswith(tag)]
    print(tag,'deg',deg,'free parameters',free,'%.1fs'%(time.time()-t0))
    return Us
U0=L
U1=solve(2,{'a':2*U0,'b':y/x,'c':z/x},'A')
print('U1 =',sp.collect(U1,L))
sw=lambda f,a,b: f.subs({a:b,b:a},simultaneous=True)
U1b=sw(U1,x,z); U1c=sw(U1,x,y)
U3=solve(4,{'a':12*U1,'b':y**3/x,'c':z**3/x},'B')
print('U3 =',sp.collect(U3,L))
U11=solve(4,{'a':2*U1b,'b':2*U1,'c':z*x},'C')
print('U11 =',sp.collect(U11,L))
import pickle; pickle.dump({'U0':U0,'U1':U1,'U3':U3,'U11':U11},open(sys.argv[1],'wb'))
