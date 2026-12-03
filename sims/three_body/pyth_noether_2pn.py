"""Pythagorean problem at 2PN: orbit and the drift of E, P, J, K = G - P t for several c.
Usage: python3 pyth_noether_2pn.py T out.npz c1 c2 ..."""
import sys, time, numpy as np, jax.numpy as jnp
from scipy.integrate import solve_ivp
from noether_2pn import conserved
from pythagorean import M, Y0, V0
if __name__=='__main__':
    T=float(sys.argv[1]); cons,acc=conserved(3,M); J_=jnp.asarray; out={}; t0=time.time()
    te=np.linspace(0,T,int(T*400)+1)
    for c in [None]+[float(x) for x in sys.argv[3:]]:
        e=0.0 if c is None else 1/c
        f=lambda t,s: np.concatenate([s[9:],np.asarray(acc(J_(s[:9]),J_(s[9:]),e))])
        def blow(t,s): return (1/e-np.sqrt((s[9:].reshape(3,3)**2).sum(1)).max()) if e>0 else 1.0
        blow.terminal=True
        sol=solve_ivp(f,(0,T),np.concatenate([Y0,V0]),method='DOP853',rtol=1e-12,atol=1e-13,t_eval=te,events=[blow])
        Q=[cons(J_(s[:9]),J_(s[9:]),e) for s in sol.y.T]
        k='N' if c is None else f'c{c:g}'
        out[k+'_t']=sol.t; out[k+'_y']=sol.y
        out[k+'_E']=np.array([float(q[0]) for q in Q]); out[k+'_P']=np.array([np.asarray(q[1]) for q in Q])
        out[k+'_J']=np.array([np.asarray(q[2]) for q in Q])
        out[k+'_K']=np.array([np.asarray(q[3])-np.asarray(q[1])*t for q,t in zip(Q,sol.t)])
        vmax=np.sqrt((sol.y[9:].reshape(3,3,-1)**2).sum(1)).max()
        print(k,'status',sol.status,'t_end',sol.t[-1],'vmax',vmax,'dE',np.abs(out[k+'_E']-out[k+'_E'][0]).max(),
              'dK',np.abs(out[k+'_K']-out[k+'_K'][0]).max(),f'{time.time()-t0:.0f}s',flush=True)
    np.savez_compressed(sys.argv[2],**out)
