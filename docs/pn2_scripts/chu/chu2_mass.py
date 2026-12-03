import sympy as sp
src=open('chu2_check.py').read()
src=src.replace("num={G:1,M1:sp.Rational(3,2),M2:sp.Rational(5,7)}","num={G:1}")
src=src.replace("return sp.nsimplify(ex.subs(rep3).subs(num))","return sp.expand(ex.subs(rep3).subs(num))")
src=src.replace("m1n,m2n=num[M1],num[M2]","m1n,m2n=M1,M2")
src=src.split("for k in range(3):\n    print('k'")[0]
import itertools
cases={'static':([0,0,0],[0,0,0]),'along_n':([2,3,6],[0,0,0]),'perp':([3,-2,0],[0,0,0])}
for name,(vv1,vv2) in cases.items():
    s=src.replace("v1=[R(),R(),R()]; v2=[R(),R(),R()]",f"v1={vv1}; v2={vv2}")
    g={}
    exec(s,g)
    sp_=g['sp']; sol=g['sol']; A4=g['A4']; ours1=g['ours1']; e=g['e']; n12=g['n12']
    d=[sp_.factor(sp_.expand(sol[A4[k]]-sp_.expand(ours1[k]).coeff(e,4))) for k in range(3)]
    print(name, d, flush=True)
