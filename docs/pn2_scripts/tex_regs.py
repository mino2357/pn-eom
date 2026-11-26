import pickle, sympy as sp, re
from dalg import e, G, m1, m2
out=pickle.load(open('regs_vec.pkl','rb'))
R=sp.Symbol('R',positive=True)
ren={'(nv1)':r'(n_{12}v_1)','(nv2)':r'(n_{12}v_2)','v1^2':r'v_1^2','v2^2':r'v_2^2','(v1v2)':r'(v_1v_2)',
     '(na1)':r'(n_{12}a_1)','(na2)':r'(n_{12}a_2)','(v1a2)':r'(v_1a_2)','(v2a2)':r'(v_2a_2)','(v1a1)':r'(v_1a_1)',
     '(nb2)':r'(n_{12}\dot a_2)','(v2b2)':r'(v_2\dot a_2)','(v1b2)':r'(v_1\dot a_2)','a2^2':r'a_2^2','(a1a2)':r'(a_1a_2)'}
ren['c2z']=r'(n_{12}\ddot a_2)'
PH={}
def T(x):
    x=sp.sympify(x)
    sub={}
    for s in x.free_symbols:
        if s.name in ren:
            ph='XQ'+chr(97+list(ren).index(s.name))+'q'; PH[ph]='{'+ren[s.name]+'}'; sub[s]=sp.Symbol(ph)
        elif s.name=='R': sub[s]=sp.Symbol('XQRR'); PH['XQRR']='r_{12}'
    return x.subs(sub)
def L(x):
    t=sp.latex(x)
    for k in sorted(PH,key=len,reverse=True): t=t.replace(k,PH[k])
    return t
basis={'n':r'n_{12}^i','v1':r'v_1^i','v2':r'v_2^i','a1':r'a_1^i','a2':r'a_2^i','b2':r'\dot a_2^i'}
def vec_tex(d,maxo=4):
    lines=[]
    for k in range(0,maxo+1,2):
        parts=[]
        for B,cf in d.items():
            c=sp.expand(cf).coeff(e,k)
            if c==0: continue
            parts.append(r'\left['+L(sp.collect(sp.expand(T(c)),[sp.Symbol('G')]))+r'\right]'+basis[B])
        if parts: lines.append((k,' + '.join(parts)))
    return lines
for key in ['dV','Vi','DVi','vdVi','Wv','DWv','vvdW','R','DR','vdR','dX','dX_X1','dX_X2','dX_X3','dX_X4','dX_X5','dX_X6c','dX_X6nc']:
    print('=== ',key)
    for k,l in vec_tex(out[key]): print('  c^-%d:'%k, l)
