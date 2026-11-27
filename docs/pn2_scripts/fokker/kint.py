"""Three-point definite integral K(a;b,c) of the harmonic 2PN three-body Lagrangian, by 3D quadrature.
Cells: smooth partition of unity w_p = r_p^-k / sum_q r_q^-k, spherical coordinates about each point."""
import numpy as np
def _grid(nr, nth, nph):
    xr,wr=np.polynomial.legendre.leggauss(nr); rho=(xr+1)/2; wr=wr/2
    xt,wt=np.polynomial.legendre.leggauss(nth)
    ph=(np.arange(nph)+0.5)*2*np.pi/nph; wp=np.full(nph,2*np.pi/nph)
    return rho,wr,xt,wt,ph,wp
def integrate(F, pts, nr=60, nth=40, nph=80, k=6):
    """int d^3x F(x) with F having integrable singularities at pts (list of 3-vectors)."""
    pts=[np.asarray(p,float) for p in pts]
    rho,wr,xt,wt,ph,wp=_grid(nr,nth,nph)
    Lsc=min(np.linalg.norm(p-q) for i,p in enumerate(pts) for q in pts[i+1:])
    tot=0.0
    for p in pts:
        # orient polar axis towards the nearest other point (singular directions on the axis)
        others=[q for q in pts if q is not p]
        ax=others[np.argmin([np.linalg.norm(q-p) for q in others])]-p; ax/=np.linalg.norm(ax)
        tmp=np.array([1.0,0,0]) if abs(ax[0])<0.9 else np.array([0,1.0,0])
        e1=np.cross(ax,tmp); e1/=np.linalg.norm(e1); e2=np.cross(ax,e1)
        r=Lsc*rho/(1-rho); jac=Lsc/(1-rho)**2
        RR,TT,PP=np.meshgrid(r,xt,ph,indexing='ij')
        st=np.sqrt(1-TT**2)
        n=TT[...,None]*ax+st[...,None]*(np.cos(PP)[...,None]*e1+np.sin(PP)[...,None]*e2)
        x=p+RR[...,None]*n
        d=[np.linalg.norm(x-q,axis=-1) for q in pts]
        me=[i for i,q in enumerate(pts) if q is p][0]
        w=d[me]**-k/sum(di**-k for di in d)
        val=F(x)*w*RR**2
        tot+=np.einsum('i,j,k,ijk->',wr*jac,wt,wp,val)
    return tot
def _geom(x,p):
    d=x-p; r=np.linalg.norm(d,axis=-1); return r,d/r[...,None]
def Dcontr(x, ya, yc, A, B):
    """A_i B_j D_ij(a,c)(x),  D_ij(a,c) = d_{a i} d_{c j} ln(r_a + r_c + r_ac)"""
    ra,na=_geom(x,ya); rc,nc=_geom(x,yc)
    rac=np.linalg.norm(ya-yc); nac=(ya-yc)/rac; S=ra+rc+rac
    dotv=lambda U,W: np.sum(U*W,axis=-1)
    return -(dotv(A,B)-dotv(A,nac)*dotv(B,nac))/(rac*S)+(dotv(A,nac)-dotv(A,na))*(dotv(B,nc)+dotv(B,nac))/S**2
def K_integrand(x, ya, yb, yc):
    ra,na=_geom(x,ya); rb,nb=_geom(x,yb); rc,nc=_geom(x,yc)
    dotv=lambda U,W: np.sum(U*W,axis=-1)
    J1=(dotv(nb,nc)-dotv(na,nb)*dotv(na,nc))/(4*ra**2*rb**2*rc**2)
    J23=(Dcontr(x,ya,yc,na,nb)+Dcontr(x,ya,yc,nb,na))/(ra**2*rb**2)
    return J1+J23
def K(ya,yb,yc,**kw):
    ya,yb,yc=[np.asarray(q,float) for q in (ya,yb,yc)]
    return integrate(lambda x: K_integrand(x,ya,yb,yc),[ya,yb,yc],**kw)
if __name__=='__main__':
    y1=np.array([0.,0,0]); y2=np.array([0.3,-0.4,1.2]); r12=np.linalg.norm(y1-y2)
    def F1212(x):
        r1,n1=_geom(x,y1); r2,n2=_geom(x,y2); return Dcontr(x,y1,y2,n1,n2)/(r1**2*r2**2)
    def F1221(x):
        r1,n1=_geom(x,y1); r2,n2=_geom(x,y2); return Dcontr(x,y1,y2,n2,n1)/(r1**2*r2**2)
    for (nr,nth,nph) in [(40,30,40),(80,60,80),(120,90,120)]:
        a=integrate(F1212,[y1,y2],nr,nth,nph)*r12**3/np.pi; b=integrate(F1221,[y1,y2],nr,nth,nph)*r12**3/np.pi
        print(nr,nth,nph,'J(12|12) r^3/pi =',a,' (exact -4)   J(12|21) r^3/pi =',b,' (exact -2)')
    # Pythagorean triangle: masses 3,4,5 at (1,3),(-2,-1),(1,-1)
    P=[np.array([1.,3,0]),np.array([-2.,-1,0]),np.array([1.,-1,0])]
    for (nr,nth,nph) in [(60,40,60),(100,70,100),(140,100,140)]:
        print(nr,nth,nph,'K(1;2,3), K(2;1,3), K(3;1,2) =',K(P[0],P[1],P[2],nr=nr,nth=nth,nph=nph),K(P[1],P[0],P[2],nr=nr,nth=nth,nph=nph),K(P[2],P[0],P[1],nr=nr,nth=nth,nph=nph))
