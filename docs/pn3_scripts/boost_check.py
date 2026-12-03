"""Lorentz-boost invariance of the sectors of the Fokker Lagrangian (off-shell, for arbitrary world-lines).
Infinitesimal boost with velocity w:  delta y_a = -w t + (w.y_a) v_a / c^2  (exact at first order in w).
For each sector (fixed power of G and of the masses) L = sum_n c^(-2n) L_2n the variation must be a total time derivative order by order:
     delta_Gal L_2n + delta_1 L_(2n-2) = dF/dt,
delta_Gal: v_a -> v_a - w;   delta_1: delta y_a = (w.y_a) v_a, with the induced variation of all time derivatives.
Test: the generalized Euler-Lagrange expression of the left-hand side vanishes for random jets.
Usage: python3 boost_check.py"""
import sys, numpy as np, sympy as sp, jax, jax.numpy as jnp
from math import comb
jax.config.update('jax_enable_x64', True)
import g2, pm1
from g2_check import ELgen, highest
from onebody_check import fn
import g2_pair_data as gd, onebody_data as od
load=lambda s: sp.sympify(s,locals={'D':g2.Dn})
def variation(Llo,Lhi,wv):
    """Lambda(J) = delta_Gal L_hi + delta_1 L_lo  (J: jets (T,6), rows = time derivatives)"""
    def lam(J):
        T=J.shape[0]
        dG=jnp.zeros_like(J).at[1].set(-jnp.concatenate([wv,wv]))
        rows=[]
        for n in range(T):
            r=jnp.zeros(6)
            for k in range(n+1):
                if n-k+1<T:
                    r=r+comb(n,k)*jnp.concatenate([(wv@J[k,:3])*J[n-k+1,:3],(wv@J[k,3:])*J[n-k+1,3:]])
            rows.append(r)
        d1=jnp.stack(rows)
        out=jax.jvp(Lhi,(J,),(dG,))[1]
        if Llo is not None: out=out+jax.jvp(Llo,(J,),(d1,))[1]
        return out
    return lam
def check(name,exprs):
    """exprs: list of sympy expressions L_0, L_2, ... (consecutive orders) of one sector; returns [(residual, size of the Galilean piece)]"""
    rng=np.random.default_rng(1); wv=jnp.asarray(rng.normal(size=3)); out=[]
    for n in range(len(exprs)):
        hi=exprs[n]; lo=exprs[n-1] if n>0 else None
        K=max(highest(hi),highest(lo) if lo is not None else 0,1)+1          # delta_1 raises the derivative order by one
        Lhi=fn(hi,K); Llo=fn(lo,K) if lo is not None else None
        J=jnp.asarray(rng.normal(size=(2*K+2,6)))
        lam=variation(Llo,Lhi,wv)
        E=ELgen(lam,K)(J)
        # scale: Euler-Lagrange expression of the two pieces separately
        E1=ELgen(variation(None,Lhi,wv),K)(J)
        print(f'{name}, order {n}: max |EL(delta L)| = {float(jnp.abs(E).max()):.1e}   (the Galilean piece alone: {float(jnp.abs(E1).max()):.1e})',flush=True)
        out.append((float(jnp.abs(E).max()),float(jnp.abs(E1).max())))
    return out
if __name__=='__main__':
    which=sys.argv[1:] or ['G1','G2','G3']
    lnD=sp.log(g2.Dn)
    if 'G1' in which: check('G^1 (1PM)',[pm1.L1PM(n) for n in range(3)])
    if 'G2' in which:
        check('G^2 m_a^2 m_b, finite + log',[load(gd.FINITE[k])-2*load(gd.POLE[k])*lnD for k in (2,4,6)])
        check('G^2 m_a^2 m_b, pole part',[sp.Integer(0),sp.Integer(0),load(gd.POLE[6])][2:])
    if 'G3' in which:
        check('G^3 m_a^3 m_b, finite + log',[load(od.SECTOR[k]['finite'])-3*load(od.SECTOR[k]['pole'])*lnD for k in ((3,4),(3,6))])
        check('G^3 m_a^3 m_b, pole part',[load(od.SECTOR[(3,6)]['pole'])])
