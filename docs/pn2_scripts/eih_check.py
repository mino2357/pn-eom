import numpy as np
rng=np.random.default_rng(7)
N=4; G=1.3; c=7.0
m=rng.uniform(0.5,2,N); y=rng.normal(size=(N,3)); v=rng.normal(size=(N,3))*0.8
def aN(i):
    return sum(-G*m[j]*(y[i]-y[j])/np.linalg.norm(y[i]-y[j])**3 for j in range(N) if j!=i)
AN=[aN(i) for i in range(N)]
def ours(a):
    # potentials-level 1PN formula derived in the note
    dV=np.zeros(3); V=0; Vi=np.zeros(3); dVdt=0; dVidt=np.zeros(3); vdVi=np.zeros(3)
    va=v[a]
    for b in range(N):
        if b==a: continue
        rv=y[a]-y[b]; r=np.linalg.norm(rv); n=rv/r
        Vb_corr=1.5*v[b]@v[b]-sum(G*m[cc]/np.linalg.norm(y[b]-y[cc]) for cc in range(N) if cc!=b)
        dV+=-G*m[b]*n/r**2*(1+Vb_corr/c**2)
        nvb=n@v[b]
        dV+=G*m[b]/(2*c**2)*((-n*(v[b]@v[b])-2*nvb*v[b]+3*nvb**2*n)/r**2-(AN[b]-n*(n@AN[b]))/r)
        V+=G*m[b]/r; Vi+=G*m[b]*v[b]/r
        dVdt+=-G*m[b]*n@(va-v[b])/r**2
        dVidt+=G*m[b]*(AN[b]/r-v[b]*(n@(va-v[b]))/r**2)
        vdVi+=-G*m[b]*(va@v[b])*n/r**2
    dVN=AN[a]
    return dV+( (va@va)*dVN-4*V*dVN-4*vdVi-(va@dVN)*va-3*dVdt*va+4*dVidt )/c**2
def eq4(i):
    a=np.zeros(3)
    for j in range(N):
        if j==i: continue
        rij=y[i]-y[j]; r=np.linalg.norm(rij); n=rij/r
        a+=-G*m[j]*rij/r**3
        br=4*G*m[j]/r+5*G*m[i]/r
        for k in range(N):
            if k in (i,j): continue
            rjk=y[j]-y[k]; rik=np.linalg.norm(y[i]-y[k])
            br+=4*G*m[k]/rik+G*m[k]/np.linalg.norm(rjk)-0.5*G*m[k]/np.linalg.norm(rjk)**3*(rij@rjk)
        br+=-v[i]@v[i]+4*v[i]@v[j]-2*v[j]@v[j]+1.5*(v[j]@n)**2
        a+=G*m[j]/(c**2*r**3)*rij*br
        s=np.zeros(3)
        for k in range(N):
            if k in (i,j): continue
            rjk=y[j]-y[k]; s+=G*m[k]/np.linalg.norm(rjk)**3*rjk
        a+=-3.5/c**2*G*m[j]/r*s
        a+=G*m[j]/(c**2*r**3)*(rij@(4*v[i]-3*v[j]))*(v[i]-v[j])
    return a
for i in range(N):
    d=ours(i)-eq4(i); print(i, np.abs(d).max(), np.abs(ours(i)-AN[i]).max())
