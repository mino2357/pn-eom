import sympy as sp, pickle
exec(open('lambda3.py').read().split("eta=sp.diag")[0].replace("T0=time.time()","T0=0"))
L=pickle.load(open('L00ii.pkl','rb')); L6=L.coeff(e,6)
print('Lambda6 =',L6)
crd='txyz'
s=sp.Symbol('sigma'); sig={k:sp.Symbol('sig_'+k) for k in ['xx','xy','xz','yy','yz','zz']}
def d1(f,c): return D(f,crd.index(c)) if c!='t' else D(f,0)/e
def Lap(f): return sum(d1(d1(f,c),c) for c in 'xyz')
# substitution for Laplacians: Delta V -> -4piG sigma ; Delta W_ij -> -4piG(sig_ij - delta sig_kk) - dV_i dV_j
Gs=sp.Symbol('G')
sk=sig['xx']+sig['yy']+sig['zz']
lapsub={}
lapsub[sym('V','xx')]=-4*sp.pi*Gs*s-sym('V','yy')-sym('V','zz')
for ij in ['xx','xy','xz','yy','yz','zz']:
    i,j=ij
    src=-4*sp.pi*Gs*(sig[ij]-(sk if i==j else 0))-sym('V',i)*sym('V',j)
    lapsub[sym('W'+ij,'xx')]=src-sym('W'+ij,'yy')-sym('W'+ij,'zz')
Wtr=W(0,0)+W(1,1)+W(2,2)
rhs=(-8*Lap(V*Wtr)-sp.Rational(32,3)*Lap(V**3)+8*(2*V*sym('V','tt')+2*sym('V','t')**2)-16*V*sym('V','tt')
     -16*sp.pi*Gs*(8*V**2+4*Wtr)*s-L6)/16
rhs=sp.expand(sp.expand(rhs).subs(lapsub))
# BFP X source
bfp=(-4*sp.pi*Gs*V*sk+2*sum(Vi[i]*sym('V','t'+'xyz'[i]) for i in range(3))+V*sym('V','tt')+sp.Rational(3,2)*sym('V','t')**2
     -2*sum(sym('V'+'xyz'[j],'xyz'[i])*sym('V'+'xyz'[i],'xyz'[j]) for i in range(3) for j in range(3))
     +sum(W(i,j)*sym('V','xyz'[i]+'xyz'[j]) for i in range(3) for j in range(3)))
bfp=sp.expand(bfp.subs(lapsub))
diff=sp.expand(rhs-bfp)
print('rhs - BFP =',diff)
