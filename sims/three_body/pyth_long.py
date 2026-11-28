"""Long-time integration of the Pythagorean three-body problem (G = 1, masses 3, 4, 5 at rest at the vertices of a 3-4-5 triangle):
Newton, 1PN and 2PN (harmonic-gauge Fokker Lagrangian, order-reduced; conservative, no radiation reaction).
Usage: python3 pyth_long.py T_END out.npz model [rtol]      model: N  |  c<value>_o<order>   e.g.  c300_o2
Stops when a speed exceeds c (the PN expansion is then meaningless)."""
import sys, time, numpy as np, jax.numpy as jnp
from scipy.integrate import solve_ivp
from pn3 import system
M=[3.,4.,5.]
Y0=np.array([1.,3,0, -2,-1,0, 1,-1,0]); V0=np.zeros(9)
def run(acc,energy,c,order,T,rtol,nout):
    e=0.0 if c is None else 1.0/c
    f=lambda t,s: np.concatenate([s[9:],np.asarray(acc(jnp.asarray(s[:9]),jnp.asarray(s[9:]),e,order))])
    def blow(t,s):
        v=np.sqrt((s[9:].reshape(3,3)**2).sum(1)).max(); return (1.0/e-v) if e>0 else 1.0
    blow.terminal=True
    sol=solve_ivp(f,(0,T),np.concatenate([Y0,V0]),method='DOP853',rtol=rtol,atol=rtol*1e-2,t_eval=np.linspace(0,T,nout),events=[blow])
    E=np.array([float(energy(jnp.asarray(s[:9]),jnp.asarray(s[9:]),e)) for s in sol.y.T[::50]])
    return sol,E
if __name__=='__main__':
    T=float(sys.argv[1]); model=sys.argv[3]; rtol=float(sys.argv[4]) if len(sys.argv)>4 else 1e-12
    c,order=(None,0) if model=='N' else (float(model.split('_o')[0][1:]),int(model.split('_o')[1]))
    acc,energy=system(3,M); t0=time.time()
    sol,E=run(acc,energy,c,order,T,rtol,int(T*2000)+1)
    y=sol.y; pos=y[:9].reshape(3,3,-1); vel=y[9:].reshape(3,3,-1)
    rmin={f'{a}{b}':float(np.sqrt(((pos[a]-pos[b])**2).sum(0)).min()) for a,b in ((0,1),(0,2),(1,2))}
    vmax=float(np.sqrt((vel**2).sum(1)).max())
    print(f'{model} rtol={rtol:g}: status={sol.status} t_end={sol.t[-1]:.3f} nfev={sol.nfev} |dE|max={np.abs(E-E[0]).max():.2e} (E0={E[0]:.6f})  r_min={rmin}  v_max={vmax:.3f}  {time.time()-t0:.0f}s',flush=True)
    np.savez_compressed(sys.argv[2],t=sol.t,y=y,E=E,status=sol.status)
