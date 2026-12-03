"""Pythagorean problem with the three 1PN systems.  Usage: python3 pyth_1pn.py T out.npz c1 c2 ..."""
import sys, time, numpy as np, jax.numpy as jnp
from scipy.integrate import solve_ivp
from pn1_systems import systems
M=[3.,4.,5.]; Y0=np.array([1.,3,0,-2,-1,0,1,-1,0]); Z9=np.zeros(9)
S=systems(3,M); mm=np.repeat(M,3)
J=lambda a: jnp.asarray(a)
def integ(f,T,events=None,rtol=1e-12):
    return solve_ivp(f,(0,T),np.concatenate([Y0,Z9]),method='DOP853',rtol=rtol,atol=1e-14,t_eval=np.linspace(0,T,int(T*400)+1),events=events)
def runs(c,T):
    e=1.0/c; out={}
    fA=lambda t,s: np.concatenate([s[9:],np.asarray(S['accA'](J(s[:9]),J(s[9:]),e))])
    sol=integ(fA,T); out['A']=(sol.t,sol.y,np.array([float(S['energyL'](J(s[:9]),J(s[9:]),e)) for s in sol.y.T]),'completed')
    def fB(t,s):
        a,lam=S['accB'](J(s[:9]),J(s[9:]),e); return np.concatenate([s[9:],np.asarray(a)])
    def sing(t,s): return float(S['accB'](J(s[:9]),J(s[9:]),e)[1])-1e-3
    sing.terminal=True
    sol=integ(fB,T,events=[sing]); out['B']=(sol.t,sol.y,np.array([float(S['energyL'](J(s[:9]),J(s[9:]),e)) for s in sol.y.T]),'completed' if sol.status==0 else 'mass matrix singular')
    def fC(t,s):
        dy,dp=S['rhsC'](J(s[:9]),J(s[9:]),e); return np.concatenate([np.asarray(dy),np.asarray(dp)])
    sol=integ(fC,T)
    vel=np.array([np.asarray(S['rhsC'](J(s[:9]),J(s[9:]),e)[0]) for s in sol.y.T]).T
    out['C']=(sol.t,np.vstack([sol.y[:9],vel]),np.array([float(S['H'](J(s[:9]),J(s[9:]),e)) for s in sol.y.T]),'completed' if sol.status==0 else sol.message)
    return out
if __name__=='__main__':
    T=float(sys.argv[1]); res={}; t0=time.time()
    fN=lambda t,s: np.concatenate([s[9:],np.asarray(S['aN'](J(s[:9])))])
    sol=integ(fN,T); res['N_t']=sol.t; res['N_y']=sol.y
    for c in [float(x) for x in sys.argv[3:]]:
        o=runs(c,T)
        for k,(t,y,E,why) in o.items():
            res[f'c{c:g}_{k}_t']=t; res[f'c{c:g}_{k}_y']=y; res[f'c{c:g}_{k}_E']=E; res[f'c{c:g}_{k}_why']=why
            print(f'c={c:g} ({k}) {why} t_end={t[-1]:.3f} max|dE/E|={np.abs(E/E[0]-1).max():.2e} {time.time()-t0:.0f}s',flush=True)
    np.savez_compressed(sys.argv[2],**res)
