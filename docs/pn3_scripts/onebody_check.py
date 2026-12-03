"""Compare the sectors G^n m_a^n m_b obtained from the single-body metric (onebody_eval.py) with
   n = 1: the 1PM Lagrangian (pm1.py);   n = 2: the pair terms of g2d.py (g2_pair_data.py).
The generalized Euler-Lagrange expressions (with respect to both particles, arbitrary jets) must coincide.
Usage: python3 onebody_check.py onebody.pkl"""
import sys, pickle, numpy as np, sympy as sp, jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
import g2, pm1
from g2_check import ELgen, highest
import g2_pair_data as data
def fn(expr,K):
    d=[g2.A[0][i]-g2.B[0][i] for i in range(3)]
    ex=expr.subs(g2.Dn,sp.sqrt(sum(g2.dvec[i]**2 for i in range(3)))).subs({g2.dvec[i]:d[i] for i in range(3)})
    args=[[g2.A[n][i] for n in range(K+1) for i in range(3)],[g2.B[n][i] for n in range(K+1) for i in range(3)]]
    f=sp.lambdify(args,ex,modules='jax',cse=True)
    return lambda J: f(J[:K+1,:3].reshape(-1),J[:K+1,3:].reshape(-1))
loc={'D':g2.Dn}
def load(s): return sp.sympify(s,locals=loc)
if __name__=='__main__':
    ob=pickle.load(open(sys.argv[1],'rb')); rng=np.random.default_rng(5)
    def compare(name,new,ref):
        K=max(highest(new),highest(ref),1); T=2*K+1
        J=jnp.asarray(rng.normal(size=(T,6)))
        En=ELgen(fn(new,K),K)(J); Er=ELgen(fn(ref,K),K)(J)
        print(f'{name}: max |EL(single-body metric) - EL(reference)| = {float(jnp.abs(En-Er).max()):.1e}   (scale {float(jnp.abs(Er).max()):.1e}; highest derivative {K})',flush=True)
    for (n,order) in sorted(ob):
        e=ob[(n,order)]
        if n==1 and order<=4:      # (c^-6 at O(G) needs 6th derivatives; that sector is checked separately in pm1.py)
            compare(f'G^1, c^-{order}',load(e['finite']),pm1.L1PM(order//2))
        if n==2 and order in data.FINITE:
            pole=load(data.POLE[order]); ref=load(data.FINITE[order])-2*pole*sp.log(g2.Dn)
            new=load(e['finite'])-2*load(e['pole'])*sp.log(g2.Dn)
            compare(f'G^2, c^-{order}',new,ref)
            if pole!=0:
                from g2_pole_breakdown import canonical
                print('   pole residues, reduced modulo total derivatives (c1,c2,c3):  single-body metric',canonical(load(e['pole'])),'  g2d',canonical(pole))
