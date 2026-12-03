"""Bound two-body orbit at Newtonian, 1PN, 2PN, 3PN order (harmonic coordinates, conservative part) and periastron advance.
Usage: python3 orbit_orders.py fig.png [c]"""
import sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from lrr339 import rhs, energy
plt.rcParams.update({'font.family':['DejaVu Sans','WenQuanYi Zen Hei'],'mathtext.fontset':'dejavusans','axes.spines.top':False,
                     'axes.spines.right':False,'axes.grid':True,'grid.color':'#e6e6e6','grid.linewidth':0.6,'axes.axisbelow':True})
m1,m2,G=3.0,5.0,1.0; M=m1+m2; a,ecc=1.0,0.4
c=float(sys.argv[2]) if len(sys.argv)>2 else 30.0
ra=a*(1+ecc); vr=np.sqrt(G*M*(1-ecc)/(a*(1+ecc))); T=2*np.pi*np.sqrt(a**3/(G*M)); NORB=6
s0=np.concatenate([[m2/M*ra,0,0],[-m1/M*ra,0,0],[0,m2/M*vr,0],[0,-m1/M*vr,0]])
COL={0:'#9c9c9c',1:'#84b9f3',2:'#338ced',3:'#0e3d7e'}; LAB={0:'Newton',1:'1PN',2:'2PN',3:'3PN'}
fig,axs=plt.subplots(1,3,figsize=(15,5.2),constrained_layout=True,gridspec_kw={'width_ratios':[1.15,1,1]})
adv={}; sols={}
for order in (0,1,2,3):
    sol=solve_ivp(rhs,(0,NORB*T*1.25),s0,args=(m1,m2,G,c,order),method='DOP853',rtol=1e-12,atol=1e-13,dense_output=True)
    t=np.linspace(0,NORB*T*1.25,60001); s=sol.sol(t); rel=s[0:3]-s[3:6]; r=np.linalg.norm(rel,axis=0); sols[order]=(t,rel)
    i=np.where((r[1:-1]<r[:-2])&(r[1:-1]<=r[2:]))[0]+1            # periastron passages (refined by a parabola)
    tp=[]
    for k in i:
        p=np.polyfit(t[k-1:k+2],r[k-1:k+2],2); tp.append(-p[1]/(2*p[0]))
    tp=np.array(tp); sp_=sol.sol(tp); relp=sp_[0:3]-sp_[3:6]; phi=np.unwrap(np.arctan2(relp[1],relp[0]))
    adv[order]=np.degrees(np.diff(phi))      # successive periastron angles are already reduced mod 2 pi by unwrap
    E=np.array([energy(q[0:3],q[3:6],q[6:9],q[9:12],m1,m2,G,c,order) for q in s.T[::200]])
    axs[0].plot(rel[0],rel[1],color=COL[order],lw=1.0 if order else 1.4,label=LAB[order])
    print(f'{LAB[order]:7s} periastron advance per orbit [deg]:',np.round(adv[order][:5],4),'  energy drift %.1e'%np.abs(E-E[0]).max())
axs[0].set_aspect('equal'); axs[0].set_xlabel('x₁ − x₂'); axs[0].set_ylabel('y₁ − y₂'); axs[0].legend(fontsize=9,loc='upper right')
axs[0].set_title(f'相対軌道（G = 1，m = 3, 5，c = {c:g}，{NORB} 周）',fontsize=11)
for order in (1,2,3):
    val=adv[order].mean(); axs[1].plot([order],[val],'o',color=COL[order],ms=9)
    axs[1].annotate(f'{val:.3f}',(order,val),textcoords='offset points',xytext=(0,10),ha='center',fontsize=10)
axs[1].axhline(np.degrees(6*np.pi*G*M/(c**2*a*(1-ecc**2))),color='#191919',lw=1,ls=(0,(1,1)),label='6πGM/(c²a(1−e²))')
axs[1].set_xticks([1,2,3]); axs[1].set_xticklabels(['1PN','2PN','3PN']); axs[1].set_xlim(0.5,3.5)
lo,hi=min(adv[k].mean() for k in (1,2,3)),max(adv[k].mean() for k in (1,2,3)); axs[1].set_ylim(lo-0.25*(hi-lo)-0.05,hi+0.35*(hi-lo)+0.05)
axs[1].set_ylabel('近点移動 [度/周]'); axs[1].legend(fontsize=9,loc='lower right'); axs[1].set_title('1 周あたりの近点移動（Newton は 0）',fontsize=11)
t,rel3=sols[3]
for lo in (0,1,2):
    axs[2].semilogy(t/T,np.maximum(np.linalg.norm(sols[lo][1]-rel3,axis=0),1e-16),color=COL[lo],lw=1.2,label=f'{LAB[lo]} − 3PN')
axs[2].set_xlabel('時間 / Newton の周期'); axs[2].set_ylabel('相対位置の差'); axs[2].legend(fontsize=9,loc='lower right'); axs[2].set_title('3PN の軌道との差',fontsize=11)
th=np.degrees(6*np.pi*G*M/(c**2*a*(1-ecc**2)))
fig.suptitle('2 体の束縛軌道：PN 次数による違い（調和座標，保存的部分．3PN は Living Review 式 (339)，r′₀ = 1）',fontsize=11.5)
fig.savefig(sys.argv[1],dpi=140)
