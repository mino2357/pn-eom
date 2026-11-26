import pickle, sympy as sp
from vecform import *
res=pickle.load(open('regs.pkl','rb')); xh=pickle.load(open('xhat.pkl','rb'))
def S(x): return scalar_fit(x)
def Vf(x): return vector_fit(x)
out={}
out['V']=S(res['V']); out['DV']=S(res['DV']); out['dV']=Vf(res['dV'])
out['Vi']=Vf(res['Vi']); out['DVi']=Vf(res['DVi'])
# dV_i/dx^j contracted with v1^j and as gradient of (V_j v1^j)
out['vdVi']=Vf([sum(res['dVi'][j][k]*v1[j] for j in I3) for k in I3])
out['R']=Vf(res['R']); out['DR']=Vf(res['DR'])
out['vdR']=Vf([sum(res['dR'][j][k]*v1[j] for j in I3) for k in I3])
out['Wv']=Vf([sum(res['W'][min(i,j)][max(i,j)]*v1[j] for j in I3) for i in I3])
out['DWv']=Vf([sum(res['DW'][min(i,j)][max(i,j)]*v1[j] for j in I3) for i in I3])
out['vvdW']=Vf([sum(res['dW'][min(i,j)][max(i,j)][k]*v1[i]*v1[j] for i in I3 for j in I3) for k in I3])
out['dX']=Vf(xh['total'])
for k,v in xh.items():
    if k!='total': out['dX_'+k]=Vf(v)
pickle.dump(out,open('regs_vec.pkl','wb'))
for k,v in out.items(): print(k,':',v,flush=True)
