"""N-body 2PN Fokker Lagrangian in harmonic gauge (on-shell reduced form).
L = L0 + e^2 L2 + e^4 L4,  e = 1/c.   Positions are sympy functions of t.
The G^3 term T_NC = (1/(4 pi G)) int W^NC_ij d_iV d_jV is supplied by `tnc` (two-body value by default)."""
import sympy as sp
G,e=sp.symbols('G epsilon',positive=True)
t=sp.Symbol('t')
R=sp.Rational
def dot(A,B): return sum(a*b for a,b in zip(A,B))
I3=range(3)
dl=lambda i,j: 1 if i==j else 0

def build(N, masses, X, tnc=None, include_K=True):
    V=[[sp.diff(c,t) for c in X[a]] for a in range(N)]
    A=[[sp.diff(c,t,2) for c in X[a]] for a in range(N)]
    m=masses
    def rv(a,b): return [X[a][k]-X[b][k] for k in I3]
    def r(a,b): return sp.sqrt(dot(rv(a,b),rv(a,b)))
    def n(a,b): return [q/r(a,b) for q in rv(a,b)]
    others=lambda a: [b for b in range(N) if b!=a]
    U=[sum(G*m[b]/r(a,b) for b in others(a)) for a in range(N)]
    Vi=[[sum(G*m[b]*V[b][k]/r(a,b) for b in others(a)) for k in I3] for a in range(N)]
    # regularized D_ij(b,c) at particle a
    def Dreg(b,c,a):
        if b==a and c==a: return [[0]*3 for _ in I3]
        if b==c:
            nn=n(a,b); return [[(dl(i,j)-nn[i]*nn[j])/(4*r(a,b)**2) for j in I3] for i in I3]
        if b==a or c==a:
            o=c if b==a else b; nn=n(a,o)
            return [[(2*nn[i]*nn[j]-dl(i,j))/(2*r(a,o)**2) for j in I3] for i in I3]
        S=r(a,b)+r(a,c)+r(b,c); nbc=n(b,c); nab=n(a,b); nac=n(a,c)
        return [[-(dl(i,j)-nbc[i]*nbc[j])/(r(b,c)*S)+(nbc[i]-nab[i])*(nac[j]+nbc[j])/S**2 for j in I3] for i in I3]
    # ---------------- L0, L2 ----------------
    L0=sum(m[a]*dot(V[a],V[a])/2 for a in range(N))+sum(m[a]*U[a] for a in range(N))/2
    L2=sum(m[a]*dot(V[a],V[a])**2/8 for a in range(N))
    for a in range(N):
        for b in others(a):
            nab=n(a,b)
            L2+=G*m[a]*m[b]/r(a,b)*(R(3,2)*dot(V[a],V[a])-R(7,4)*dot(V[a],V[b])-R(1,4)*dot(nab,V[a])*dot(nab,V[b]))
        L2+=-m[a]*U[a]**2/2
    # ---------------- L4 ----------------
    L4=0
    Wkk=[]; 
    for a in range(N):
        va=V[a]; va2=dot(va,va)
        Wreg=[[sum(G*m[b]*(V[b][i]*V[b][j]-dl(i,j)*dot(V[b],V[b]))/r(a,b) for b in others(a)) for j in I3] for i in I3]
        Dsum=[[0]*3 for _ in I3]
        Qa=0; TWC=0
        for b in range(N):
            for c in range(N):
                D=Dreg(b,c,a)
                if all(D[i][j]==0 for i in I3 for j in I3): continue
                w=G**2*m[b]*m[c]
                for i in I3:
                    for j in I3:
                        Dsum[i][j]+=w*D[i][j]
                tr=sum(D[k][k] for k in I3)
                Qa+=w*(6*sum(V[b][i]*V[c][j]*D[i][j] for i in I3 for j in I3)-8*sum(V[b][j]*V[c][i]*D[i][j] for i in I3 for j in I3)
                       +8*dot(V[b],V[c])*tr+4*sum(va[i]*V[c][j]*D[i][j] for i in I3 for j in I3))
        Wfull=[[Wreg[i][j]-Dsum[i][j] for j in I3] for i in I3]           # (W_ij)_a = W^C + W^NC
        Wtr=sum(Wfull[k][k] for k in I3)
        TWC=-sum((va[i]*va[j]-dl(i,j)*va2)*Dsum[i][j] for i in I3 for j in I3)
        L4+=m[a]*(va2**3/16+R(7,8)*U[a]*va2**2+R(7,4)*U[a]**2*va2+U[a]**3/4-2*dot(Vi[a],va)*va2+4*U[a]*dot(Vi[a],va)
                  +sum(Wfull[i][j]*va[i]*va[j] for i in I3 for j in I3)-U[a]*Wtr/2)
        L4+=m[a]*(Qa+TWC)
    # T_V2
    s2=[R(3,2)*dot(V[a],V[a])-U[a] for a in range(N)]
    for a in range(N):
        for b in others(a):
            nab=n(a,b)
            L4+=G*m[a]*m[b]*s2[a]*s2[b]/(2*r(a,b))
            L4+=m[a]*s2[a]*G*m[b]*((dot(V[b],V[b])-dot(nab,V[b])**2)/r(a,b)-dot(nab,A[b]))/2
    # -(1/(16 pi G)) int d_t^2 X0 d_t^2 V0 = (G/48) sum_{a!=b} m_a m_b  Da Db r_ab^3,   Da = v v d_a d_a + a.d_a
    ys=[[sp.Symbol(f'yy{a}{k}') for k in I3] for a in range(N)]
    for a in range(N):
        for b in others(a):
            rr=sp.sqrt(sum((ys[a][k]-ys[b][k])**2 for k in I3))
            f=rr**3
            def Dop(g,c):
                return sum(V[c][i]*V[c][j]*sp.diff(g,ys[c][i],ys[c][j]) for i in I3 for j in I3)+sum(A[c][i]*sp.diff(g,ys[c][i]) for i in I3)
            val=Dop(Dop(f,b),a)
            val=val.subs({ys[c][k]:X[c][k] for c in range(N) for k in I3})
            L4+=G*m[a]*m[b]*val/48
    # (7): -(1/(2 pi G)) int (d_t V_i)^2
    for a in range(N):
        for b in others(a):
            nab=n(a,b)
            L4+=G*m[a]*m[b]*(dot(A[a],A[b])*r(a,b)-dot(A[a],V[b])*dot(nab,V[b])+dot(V[a],A[b])*dot(nab,V[a])
                             -dot(V[a],V[b])*(dot(V[a],V[b])-dot(nab,V[a])*dot(nab,V[b]))/r(a,b))
    # T_NC
    # T_NC = (1/(4 pi G)) int W^NC_ij d_iV d_jV : two-body part and three-body part (K(a;b,c) = pi N/(xyz)^3)
    if N>=4 and tnc is None:
        raise NotImplementedError('four-body part of T_NC needs the four-point definite integral')
    for a in range(N):
        for b in range(a+1,N):
            L4+=3*G**3*m[a]**2*m[b]**2/r(a,b)**3
    def Nnum(x,y,z):
        return (-2*z**6+2*(x+y)*z**5+2*(x**2+y**2)*z**4-2*(x**3+y**3)*z**3-R(15,8)*x*y*z**4-x*y*(x+y)*z**3
                +R(3,4)*x*y*(x**2+y**2)*z**2-x**2*y**2*z**2+R(1,8)*x*y*(x**4+y**4)-R(1,4)*x**3*y**3)
    if include_K:
        for a in range(N):
            oth=others(a)
            for i_,b in enumerate(oth):
                for c in oth[i_+1:]:
                    x,y,z=r(a,b),r(a,c),r(b,c)
                    L4+=-G**3*m[a]**2*m[b]*m[c]*Nnum(x,y,z)/(x*y*z)**3
    if tnc is not None:
        L4+=tnc(m,X,r,n)
    return L0,L2,L4
