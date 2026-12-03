# 3PN: PN expansion of the gauge-fixed Einstein-Hilbert Lagrangian density (gothic variables), cf. ../pn2_scripts/fokker/action_pn.py
#   calL = -1/2 (G_am G_bn - 1/2 G_ab G_mn) G^{rs} d_r G^{ab} d_s G^{mn} + G_ab ( d_m G^{an} d_n G^{bm} - d_m G^{am} d_n G^{bn} )
# truncated field needed at 3PN (error of the action = O(c^-8)):
#   h00+hii = -4V/c^2 - 8V^2/c^4,   h0i = -4V_i/c^3 - 8(R_i + V V_i)/c^5,   hij = -4(W_ij - delta_ij W/2)/c^4
# epsilon = 1/c; a time derivative carries one power of epsilon.  Output: calL up to epsilon^10  (pickle).
import sympy as sp, pickle, time, sys
T0=time.time()
e=sp.symbols('epsilon')
crd='txyz'
J={}
def sym(n,ders=''):
    key=n+('_'+ders if ders else '')
    if key not in J: J[key]=sp.Symbol(key)
    return J[key]
base=['V','Vx','Vy','Vz','Rx','Ry','Rz','Wxx','Wxy','Wxz','Wyy','Wyz','Wzz']
jet={}
for n in base:
    jet[sym(n)]=(n,'')
    for a in crd: jet[sym(n,a)]=(n,a)
NMAX=10
def tr(ex,n=NMAX):
    ex=sp.expand(ex); return sum(ex.coeff(e,k)*e**k for k in range(0,n+1))
def D(ex,m):
    ex=sp.expand(ex); r=0
    for s in ex.free_symbols:
        if s in jet:
            n,d=jet[s]; assert d=='' , 'second derivative needed'
            r+=sp.diff(ex,s)*sym(n,crd[m])
    return sp.expand(r*(e if m==0 else 1))
V=sym('V'); Vi=[sym('Vx'),sym('Vy'),sym('Vz')]; Ri=[sym('Rx'),sym('Ry'),sym('Rz')]
def W(i,j): return sym('W'+''.join(sorted('xyz'[i]+'xyz'[j])))
Wtr=W(0,0)+W(1,1)+W(2,2)
h=sp.zeros(4,4)
hij=[[-4*e**4*(W(i,j)-sp.Rational(1,2)*(1 if i==j else 0)*Wtr) for j in range(3)] for i in range(3)]
trh=sum(hij[i][i] for i in range(3))
h[0,0]=sp.expand(-4*e**2*V-8*e**4*V**2-trh)
for i in range(3):
    h[0,i+1]=h[i+1,0]=sp.expand(-4*e**3*Vi[i]-8*e**5*(Ri[i]+V*Vi[i]))
    for j in range(3): h[i+1,j+1]=hij[i][j]
eta=sp.diag(-1,1,1,1); Gu=eta+h
Gd=eta.copy(); term=eta.copy()
for k in range(1,5):
    term=(-term*h*eta).applyfunc(lambda x: tr(x,6)); Gd=(Gd+term).applyfunc(lambda x: tr(x,6))
R4=range(4)
dG=[[[D(Gu[a,b],m) for m in R4] for b in R4] for a in R4]     # d_m G^{ab}
print('setup',time.time()-T0,flush=True)
L=0
for a in R4:
 for b in R4:
  for m in R4:
   for n in R4:
    c=tr(Gd[a,m]*Gd[b,n]-sp.Rational(1,2)*Gd[a,b]*Gd[m,n],6)
    if c==0: continue
    s=0
    for r in R4:
     for s_ in R4:
      if Gu[r,s_]==0: continue
      s+=tr(Gu[r,s_]*dG[a][b][r]*dG[m][n][s_])
    L+=tr(-sp.Rational(1,2)*c*s)
 L=tr(L); print('A',a,time.time()-T0,flush=True)
for a in R4:
 for b in R4:
  if Gd[a,b]==0: continue
  s=0
  for m in R4:
   for n in R4:
    s+=dG[a][n][m]*dG[b][m][n]-dG[a][m][m]*dG[b][n][n]
  L+=tr(Gd[a,b]*tr(s))
L=tr(L)
print('B',time.time()-T0,flush=True)
pickle.dump({'L':L,'J':J},open(sys.argv[1],'wb'))
for k in range(4,11):
    print('e^%d: %d terms'%(k,len(sp.Add.make_args(L.coeff(e,k)))))
