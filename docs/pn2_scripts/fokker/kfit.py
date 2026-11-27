import numpy as np, pickle, itertools
from fractions import Fraction
d=pickle.load(open('kdata.pkl','rb')); x,y,z,Kv=d.T; s=x+y+z; f=Kv/np.pi
def fit(px,py,pz,ps):
    deg=px+py+pz+ps-3
    mons=[(i,j,deg-i-j) for i in range(deg+1) for j in range(deg+1-i)]
    # symmetric in x<->y: use symmetrized basis
    basis=[]; seen=set()
    for (i,j,k) in mons:
        key=(min(i,j),max(i,j),k)
        if key in seen: continue
        seen.add(key)
        basis.append((i,j,k))
    A=np.array([(x**i*y**j*z**k+(x**j*y**i*z**k if i!=j else 0)) for (i,j,k) in basis]).T/(x**px*y**py*z**pz*s**ps)[:,None]
    c,res,rk,sv=np.linalg.lstsq(A,f,rcond=None)
    r=np.abs(A@c-f).max()
    return basis,c,r,sv
for den in [(3,3,3,0),(3,3,3,1),(3,3,3,2),(2,2,3,2),(3,3,3,3),(2,2,2,2),(3,3,2,2),(2,2,3,3)]:
    basis,c,r,sv=fit(*den)
    print(den,'nbasis',len(basis),'max resid %.2e'%r,'cond %.1e'%(sv[0]/sv[-1]))
basis,c,r,sv=fit(3,3,3,0)
print('coefficients (x=r_ab, y=r_ac, z=r_bc), numerator N/(x^3 y^3 z^3):')
for (i,j,k),ci in zip(basis,c):
    fr=Fraction(ci).limit_denominator(96)
    print(f'  x^{i} y^{j} z^{k} (+sym): {ci:+.9f}  ~ {fr}   err {abs(ci-float(fr)):.1e}')
