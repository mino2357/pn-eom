"""Direct check that the explicit centre of mass (docs/pn2_conserved.md eq. (4.1)-(4.3)) satisfies dG/dt = P
order by order:  D_N G2 = P2,   D_N G4 + D_1 G2 = P4   (D_N, D_1: Newtonian / 1PN parts of the time derivative)."""
import sys, numpy as np, jax, jax.numpy as jnp
from conserved_2pn import setup
from noether_2pn import G_explicit
jax.config.update('jax_enable_x64', True)
N=int(sys.argv[1]) if len(sys.argv)>1 else 3
m=[3.,4.,5.][:N]; S=setup(N,m); g=G_explicit(N,m)
G2=lambda y,v: (16*(g(y,v,1.0)-g(y,v,0.0))-(g(y,v,2.0)-g(y,v,0.0)))/12
G4=lambda y,v: ((g(y,v,2.0)-g(y,v,0.0))-4*(g(y,v,1.0)-g(y,v,0.0)))/12
@jax.jit
def resid(y,v):
    a0,a1,a2=S['accs'](y,v); p0,p2,p4,q4=S['mom'](y,v)
    r2=jax.jvp(G2,(y,v),(v,a0))[1]-p2.reshape(N,3).sum(0)
    r4=jax.jvp(G4,(y,v),(v,a0))[1]+jax.jvp(lambda vv: G2(y,vv),(v,),(a1,))[1]-p4.reshape(N,3).sum(0)
    return jnp.abs(r2).max(), jnp.abs(r4).max(), jnp.abs(p4).max()
rng=np.random.default_rng(11)
for _ in range(4):
    y=jnp.asarray(rng.normal(size=3*N)*2); v=jnp.asarray(rng.normal(size=3*N)*0.7)
    r2,r4,s=resid(y,v); print(f'N={N}: |D_N G2 - P2| = {float(r2):.1e}   |D_N G4 + D_1 G2 - P4| = {float(r4):.1e}   (scale of p4: {float(s):.1e})')
