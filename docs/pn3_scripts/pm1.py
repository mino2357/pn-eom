# O(G) part of the harmonic-gauge Fokker Lagrangian at every PN order from the time-symmetric (1PM) action
#   S_ab = G m_a m_b int dt_a dt_b W_ab(t_a,t_b) G_sym(t_a-t_b, r),   W = 2 gam_a gam_b (1 - v_a.v_b/c^2)^2 - 1/(gam_a gam_b),
#   G_sym = [delta(tau - r/c) + delta(tau + r/c)]/(2r) = sum_k r^(2k-1)/((2k)! c^(2k)) delta^(2k)(tau)
# =>  L_ab = G m_a m_b sum_k (-1)^k/((2k)! c^(2k)) [ d_ta^k d_tb^k ( W r^(2k-1) ) ]_{ta=tb=t}          (up to total derivatives)
# Check: variational derivative of the c^-4 coefficient == that of the O(G) part of the 2PN Fokker Lagrangian (sims/three_body/fokker_L.py).
import sympy as sp, sys, random
sys.path.insert(0,'../../sims/three_body')
e=sp.Symbol('epsilon'); M=7      # highest time derivative kept as a jet
ja=[[sp.Symbol('a%d_%d'%(n,i)) for i in range(3)] for n in range(M+1)]   # ja[n][i] = d^n y_a^i/dt^n
jb=[[sp.Symbol('b%d_%d'%(n,i)) for i in range(3)] for n in range(M+1)]
def Dt(ex,jets):
    return sum(sp.diff(ex,jets[n][i])*jets[n+1][i] for n in range(M) for i in range(3) if ex.has(jets[n][i]))
def Dtot(ex): return Dt(ex,ja)+Dt(ex,jb)
dot=lambda A,B: sum(x*y for x,y in zip(A,B))
va,vb=ja[1],jb[1]; r=sp.sqrt(sum((ja[0][i]-jb[0][i])**2 for i in range(3)))
x=sp.Symbol('x')
gam=lambda v2,n: sp.series((1-x)**sp.Rational(-1,2),x,0,n+1).removeO().subs(x,e**2*v2)
gin=lambda v2,n: sp.series((1-x)**sp.Rational(1,2),x,0,n+1).removeO().subs(x,e**2*v2)
def Wk(n):
    """coefficients W_0..W_n of eps^(2j)"""
    W=sp.expand(2*gam(dot(va,va),n)*gam(dot(vb,vb),n)*(1-e**2*dot(va,vb))**2-gin(dot(va,va),n)*gin(dot(vb,vb),n))
    return [W.coeff(e,2*j) for j in range(n+1)]
def L1PM(n):
    """coefficient of G m_a m_b eps^(2n) of the pair Lagrangian"""
    W=Wk(n); L=0
    for k in range(n+1):
        ex=W[n-k]*r**(2*k-1)
        for _ in range(k): ex=Dt(ex,ja)
        for _ in range(k): ex=Dt(ex,jb)
        L+=sp.Rational((-1)**k,sp.factorial(2*k))*ex
    return L
def varder(L,jets):
    """variational derivative  sum_n (-D)^n dL/dy^(n)"""
    out=[]
    for i in range(3):
        E=0
        for n in range(M+1):
            if not L.has(jets[n][i]): continue
            t=sp.diff(L,jets[n][i])
            for _ in range(n): t=-Dtot(t)
            E+=t
        out.append(E)
    return out
if __name__=='__main__':
    random.seed(2)
    pt={s: sp.Rational(random.randint(-20,20),7) for n in range(M+1) for s in ja[n]+jb[n]}
    num=lambda ex: sp.N(ex.subs(pt),30)
    # 1PN: explicit
    na=[(ja[0][i]-jb[0][i])/r for i in range(3)]
    eih=(sp.Rational(3,2)*(dot(va,va)+dot(vb,vb))-sp.Rational(7,2)*dot(va,vb)-sp.Rational(1,2)*dot(na,va)*dot(na,vb))/r
    print('1PN: L_1PM - EIH (O(G) part) =',num(L1PM(1)-eih))
    # 2PN: compare the generalized Euler-Lagrange expressions (identically in y, v, a, da/dt, d2a/dt2) with the O(G) part of
    # the 2PN Fokker Lagrangian, evaluated by automatic differentiation (sims/three_body/eom_ad.py)
    import numpy as np, jax, jax.numpy as jnp
    from eom_ad import make
    jax.config.update('jax_enable_x64', True)
    fs=make(2); m=jnp.asarray([1.3,0.7])
    args=[ja[0]+jb[0],ja[1]+jb[1],ja[2]+jb[2]]
    def EL(L):
        gy=jax.grad(L,0); gv=jax.grad(L,1); ga=jax.grad(L,2)
        def E(y,v,a,b,c):
            _,dp=jax.jvp(gv,(y,v,a),(v,a,b))
            q1=lambda y,v,a,b: jax.jvp(ga,(y,v,a),(v,a,b))[1]
            _,d2q=jax.jvp(q1,(y,v,a,b),(v,a,b,c))
            return gy(y,v,a)-dp+d2q
        return E
    rng=np.random.default_rng(0)
    for n in (1,2):
        f=sp.lambdify(args,L1PM(n),modules='jax')
        Lp=lambda y,v,a: m[0]*m[1]*f(y,v,a)
        Lf=lambda y,v,a: jax.grad(lambda G: fs[n](y,v,a,m,G))(0.0)      # coefficient of G^1
        for _ in range(2):
            y,v,a,b,c=[jnp.asarray(rng.normal(size=6)) for _ in range(5)]
            d=EL(Lp)(y,v,a,b,c)-EL(Lf)(y,v,a,b,c)
            print(f'{n}PN: max |EL(1PM) - EL(Fokker, O(G))| = {float(jnp.abs(d).max()):.1e}   scale {float(jnp.abs(EL(Lp)(y,v,a,b,c)).max()):.1e}')
    L6=L1PM(3)
    print('3PN O(G): highest time derivative of the positions in L:',max(n for n in range(M+1) if any(L6.has(s_) for s_ in ja[n]+jb[n])))
