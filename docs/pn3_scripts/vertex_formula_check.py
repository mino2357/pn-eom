"""The cubic part of the gauge-fixed gothic Lagrangian density in index form (docs/fokker_3pn.md eq. (8.4)),
   L3 = -1/2 h^{rs}(d_r h_{mn} d_s h^{mn} - c d_r h d_s h) + h_{am} d_r h^{ab} d^r h^m_b - c h_{ab} d_r h^{ab} d^r h
        - h_{ab}(d_m h^{an} d_n h^{bm} - d_m h^{am} d_n h^{bn}),      c = 1/(d-1),  indices moved with eta,
is compared with the direct expansion of the full density (the one used by g2.py), for d = 3 and generic h^{mu nu}.
Also prints the quadratic part in the same notation."""
import sympy as sp, itertools
lam=sp.Symbol('lambda'); crd='txyz'; R4=range(4); et=sp.diag(-1,1,1,1); c=sp.Rational(1,2)
def hs(m,n,der=None):
    m,n=min(m,n),max(m,n); return sp.Symbol('h%d%d'%(m,n)+('' if der is None else '_'+crd[der]))
H=sp.Matrix(4,4,lambda m,n: hs(m,n))                    # h^{mn}
dH=[[[hs(a,b,m) for m in R4] for b in R4] for a in R4]   # d_m h^{ab}
# ---- direct expansion
Gu=et+lam*H; Gd=et-lam*et*H*et+lam**2*et*H*et*H*et
def tr(z,n): z=sp.expand(z); return sum(z.coeff(lam,k)*lam**k for k in range(n+1))
L=0
for a,b,m,n in itertools.product(R4,repeat=4):
    C=tr(Gd[a,m]*Gd[b,n]-c*Gd[a,b]*Gd[m,n],1)
    if C==0: continue
    for r,s in itertools.product(R4,repeat=2):
        cg=tr(C*Gu[r,s],1)
        if cg!=0: L+=-sp.Rational(1,2)*cg*lam**2*dH[a][b][r]*dH[m][n][s]
for a,b in itertools.product(R4,repeat=2):
    g=tr(Gd[a,b],1)
    if g==0: continue
    L+=g*lam**2*sum(dH[a][n][m]*dH[b][m][n]-dH[a][m][m]*dH[b][n][n] for m in R4 for n in R4)
L=sp.expand(L); L2d=L.coeff(lam,2); L3d=L.coeff(lam,3)
# ---- index formulas
low=lambda T: et*T*et                                    # h_{mn}
Hl=low(H); e=lambda i: et[i,i]
def dHl(a,b,m): return e(a)*e(b)*dH[a][b][m]             # d_m h_{ab}
def dHm(a,b,m): return e(b)*dH[a][b][m]                  # d_m h^a_b
dtr=[sum(e(a)*dH[a][a][m] for a in R4) for m in R4]      # d_m h,  h = eta_{ab} h^{ab}
up=lambda m: e(m)                                        # d^m = eta^{mm} d_m
L2=(-sp.Rational(1,2)*sum(up(r)*(sum(dHl(m,n,r)*dH[m][n][r] for m in R4 for n in R4)-c*dtr[r]**2) for r in R4)
    +sum(e(a)*(dH[a][n][m]*dH[a][m][n]-dH[a][m][m]*dH[a][n][n]) for a in R4 for m in R4 for n in R4))
L3=(-sp.Rational(1,2)*sum(H[r,s]*(sum(dHl(m,n,r)*dH[m][n][s] for m in R4 for n in R4)-c*dtr[r]*dtr[s]) for r in R4 for s in R4)
    +sum(Hl[a,m]*up(r)*dH[a][b][r]*dHm(m,b,r) for a in R4 for m in R4 for b in R4 for r in R4)
    -c*sum(Hl[a,b]*up(r)*dH[a][b][r]*dtr[r] for a in R4 for b in R4 for r in R4)
    -sum(Hl[a,b]*(dH[a][n][m]*dH[b][m][n]-dH[a][m][m]*dH[b][n][n]) for a in R4 for b in R4 for m in R4 for n in R4))
print('quadratic part: index formula - direct expansion =',sp.expand(L2-L2d))
print('cubic part:     index formula - direct expansion =',sp.expand(L3-L3d), '  (number of monomials: %d)'%len(sp.Add.make_args(L3d)))
