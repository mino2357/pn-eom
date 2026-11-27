# Noether integrals of the exact 1PN Lagrangian system (B): P, J, and centre-of-mass integral G - P t
import numpy as np, jax.numpy as jnp
from scipy.integrate import solve_ivp
from pn1_systems import systems
M=[3.,4.,5.]; S=systems(3,M); J_=lambda a: jnp.asarray(a)
rng=np.random.default_rng(5); y0=rng.normal(size=9)*2; v0=rng.normal(size=9)*0.4
for c in (10.,20.,40.,80.):
    e=1/c
    f=lambda t,s: np.concatenate([s[9:],np.asarray(S['accB'](J_(s[:9]),J_(s[9:]),e)[0])])
    sol=solve_ivp(f,(0,3),np.concatenate([y0,v0]),method='DOP853',rtol=1e-13,atol=1e-14,t_eval=np.linspace(0,3,31))
    P=[];Jv=[];K=[];E=[]
    for t,s in zip(sol.t,sol.y.T):
        y,v=J_(s[:9]),J_(s[9:]); p=np.asarray(S['momL'](y,v,e)).reshape(3,3); Y=s[:9].reshape(3,3)
        P.append(p.sum(0)); Jv.append(np.cross(Y,p).sum(0)); K.append(np.asarray(S['Gcm'](y,v,e))-p.sum(0)*t); E.append(float(S['energyL'](y,v,e)))
    P,Jv,K,E=map(np.array,(P,Jv,K,E))
    print(f'c={c:g}: max variation  E {np.abs(E-E[0]).max():.1e}  P {np.abs(P-P[0]).max():.1e}  J {np.abs(Jv-Jv[0]).max():.1e}  G-Pt {np.abs(K-K[0]).max():.1e}   (|E|={abs(E[0]):.2f}, |P|={np.linalg.norm(P[0]):.2f}, |J|={np.linalg.norm(Jv[0]):.2f}, |G|={np.linalg.norm(K[0]):.2f})')
