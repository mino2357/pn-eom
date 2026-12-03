import sys, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
for f in font_manager.findSystemFonts():
    if 'wqy-zenhei' in f: font_manager.fontManager.addfont(f)
plt.rcParams.update({'font.family':['DejaVu Sans','WenQuanYi Zen Hei'],'font.size':10,'mathtext.fontset':'dejavusans',
    'axes.edgecolor':'#9c9c9c','axes.labelcolor':'#191919','xtick.color':'#666666','ytick.color':'#666666','axes.grid':True,
    'grid.color':'#e6e6e6','grid.linewidth':0.6,'axes.spines.top':False,'axes.spines.right':False,'text.color':'#191919','legend.frameon':False})
NEWT='#9c9c9c'; COL={'A':'#257de0','B':'#f47230','C':'#00b894'}
LAB={'A':'(A) 縮約した運動方程式','B':'(B) ラグランジアン厳密','C':'(C) ハミルトニアン'}
d=np.load(sys.argv[1]); out=sys.argv[2]; cs=[float(x) for x in sys.argv[3:]]
tN,yN=d['N_t'],d['N_y']
fig,axs=plt.subplots(3,len(cs),figsize=(4.3*len(cs),12.5),constrained_layout=True,gridspec_kw=dict(height_ratios=[1.25,0.8,0.8]))
for j,c in enumerate(cs):
    ax=axs[0,j]
    for b in range(3): ax.plot(yN[3*b],yN[3*b+1],color=NEWT,lw=0.9,label='Newton' if b==0 else None)
    vmax={}
    for k in 'ABC':
        t,y=d[f'c{c:g}_{k}_t'],d[f'c{c:g}_{k}_y']
        for b in range(3): ax.plot(y[3*b],y[3*b+1],color=COL[k],lw=0.9,label=LAB[k] if b==0 else None)
        vmax[k]=np.sqrt((y[9:].reshape(3,3,-1)**2).sum(1)).max()/c
    for (m,px,py) in [(3,1,3),(4,-2,-1),(5,1,-1)]:
        ax.plot([px],[py],'o',ms=7,color='#191919',mec='white',mew=1.5); ax.annotate(f'm={m}',(px,py),textcoords='offset points',xytext=(6,6),fontsize=9,color='#666666')
    ax.set_aspect('equal'); ax.set_xlim(-4,4); ax.set_ylim(-4,5.3); ax.set_xlabel('x'); ax.set_ylabel('y')
    ax.set_title(f'c = {c:g}   最大 v/c: A {vmax["A"]:.2g}, B {vmax["B"]:.2g}, C {vmax["C"]:.2g}',fontsize=10); ax.legend(loc='upper left',fontsize=8)
    ax2=axs[1,j]
    for k in 'ABC':
        t,E=d[f'c{c:g}_{k}_t'],d[f'c{c:g}_{k}_E']
        ax2.plot(t[1:],np.abs(E[1:]/E[0]-1)+1e-17,color=COL[k],lw=1.4,label=LAB[k])
        if t[-1]<tN[-1]-1e-6: ax2.axvline(t[-1],color=COL[k],lw=0.8,ls=':')
    ax2.set_yscale('log'); ax2.set_ylim(1e-14,10); ax2.set_xlabel('時間 t'); ax2.set_ylabel('|E(t)/E(0) − 1|'); ax2.set_title('各系の 1PN エネルギーの変動',fontsize=10); ax2.legend(fontsize=8,loc='lower right')
    ax3=axs[2,j]
    def diff(k1,k2):
        t1,y1=(tN,yN) if k1=='N' else (d[f'c{c:g}_{k1}_t'],d[f'c{c:g}_{k1}_y']); t2,y2=d[f'c{c:g}_{k2}_t'],d[f'c{c:g}_{k2}_y']
        n=min(len(t1),len(t2)); dd=(y1[:9,:n]-y2[:9,:n]).reshape(3,3,n); return t1[:n],np.sqrt((dd**2).sum(1)).max(0)
    t_,dd=diff('N','A'); ax3.plot(t_[1:],dd[1:],color=NEWT,lw=1.4,label='|A − Newton|')
    t_,dd=diff('A','B'); ax3.plot(t_[1:],dd[1:],color=COL['B'],lw=1.4,label='|B − A|')
    t_,dd=diff('A','C'); ax3.plot(t_[1:],dd[1:],color=COL['C'],lw=1.4,label='|C − A|')
    ax3.set_yscale('log'); ax3.set_ylim(1e-13,30); ax3.set_xlabel('時間 t'); ax3.set_ylabel('位置の差（3 体の最大）'); ax3.set_title('系どうしの位置の差',fontsize=10); ax3.legend(fontsize=8,loc='lower right')
fig.suptitle(f'ピタゴラス 3 体問題の 1PN（G = 1，t ≤ {tN[-1]:g}）：同じ 1PN でも打ち切り方の違う 3 つの力学系',fontsize=12)
fig.savefig(out,dpi=115)
