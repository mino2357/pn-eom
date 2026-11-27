"""Pythagorean three-body problem (masses 3,4,5 at rest at the vertices of a 3-4-5 triangle, G=1):
Newton vs 1PN vs 2PN for several values of the speed of light c.   Usage: python3 pythagorean.py T_END out.npz"""
import sys, time, numpy as np, jax.numpy as jnp
from scipy.integrate import solve_ivp
from pn3 import system
M=[3.,4.,5.]
Y0=np.array([1.,3,0, -2,-1,0, 1,-1,0]); V0=np.zeros(9)
def run(acc, energy, c, order, T, rtol=1e-11):
    e=0.0 if c is None else 1.0/c
    f=lambda t,s: np.concatenate([s[9:],np.asarray(acc(jnp.asarray(s[:9]),jnp.asarray(s[9:]),e,order))])
    def blow(t,s):   # stop when v > c (PN meaningless) or escape
        v=np.sqrt((s[9:].reshape(3,3)**2).sum(1)).max()
        return (1.0/e-v) if e>0 else 1.0
    blow.terminal=True
    sol=solve_ivp(f,(0,T),np.concatenate([Y0,V0]),method='DOP853',rtol=rtol,atol=1e-13,dense_output=False,
                  t_eval=np.linspace(0,T,int(T*400)+1),events=[blow])
    E=np.array([float(energy(jnp.asarray(s[:9]),jnp.asarray(s[9:]),e)) for s in sol.y.T[::20]])
    return sol.t, sol.y, E, sol.status
if __name__=='__main__':
    T=float(sys.argv[1]); out={}
    acc,energy=system(3,M)
    t0=time.time()
    t,y,E,st=run(acc,energy,None,0,T); out['N_t']=t; out['N_y']=y
    print('Newton',st,len(t),f'{time.time()-t0:.0f}s',flush=True)
    for c in [float(x) for x in sys.argv[3:]]:
        for order in (1,2):
            t,y,E,st=run(acc,energy,c,order,T)
            out[f'c{c:g}_o{order}_t']=t; out[f'c{c:g}_o{order}_y']=y; out[f'c{c:g}_o{order}_E']=E
            print(f'c={c:g} {order}PN status={st} t_end={t[-1]:.3f} dE={np.abs(E-E[0]).max():.2e} {time.time()-t0:.0f}s',flush=True)
    np.savez_compressed(sys.argv[2],**out)
