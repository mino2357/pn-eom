import sys, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
for f in font_manager.findSystemFonts():
    if 'wqy-zenhei' in f: font_manager.fontManager.addfont(f)
plt.rcParams.update({'font.family':['DejaVu Sans','WenQuanYi Zen Hei'],'font.size':10,'mathtext.fontset':'dejavusans',
    'axes.edgecolor':'#9c9c9c','axes.labelcolor':'#191919','xtick.color':'#666666','ytick.color':'#666666','axes.grid':True,
    'grid.color':'#e6e6e6','grid.linewidth':0.6,'axes.spines.top':False,'axes.spines.right':False,'text.color':'#191919','legend.frameon':False})
NEWT,C1,C2='#9c9c9c','#257de0','#f47230'
d=np.load(sys.argv[1]); out=sys.argv[2]; cs=[float(x) for x in sys.argv[3:]]
tN,yN=d['N_t'],d['N_y']
fig,axs=plt.subplots(2,len(cs),figsize=(4.2*len(cs),8.6),constrained_layout=True)
for j,c in enumerate(cs):
    ax=axs[0,j]
    for b in range(3): ax.plot(yN[3*b],yN[3*b+1],color=NEWT,lw=0.9,label='Newton' if b==0 else None)
    vmax=0
    for o,col in ((1,C1),(2,C2)):
        t,y=d[f'c{c:g}_o{o}_t'],d[f'c{c:g}_o{o}_y']
        for b in range(3): ax.plot(y[3*b],y[3*b+1],color=col,lw=0.9,label=f'{o}PN' if b==0 else None)
        vmax=max(vmax,np.sqrt((y[9:].reshape(3,3,-1)**2).sum(1)).max())
    for b,(m,px,py) in enumerate([(3,1,3),(4,-2,-1),(5,1,-1)]):
        ax.plot([px],[py],'o',ms=8,color='#191919',mec='white',mew=1.5); ax.annotate(f'm={m}',(px,py),textcoords='offset points',xytext=(6,6),fontsize=9,color='#666666')
    ax.set_aspect('equal'); ax.set_xlim(-4,4); ax.set_ylim(-4,4.5); ax.set_xlabel('x'); ax.set_ylabel('y')
    tend=min(d[f'c{c:g}_o1_t'][-1],d[f'c{c:g}_o2_t'][-1])
    ax.set_title(f'c = {c:g}   (最大 v/c ≈ {vmax/c:.2g})',fontsize=11); ax.legend(loc='upper left',fontsize=9)
    ax2=axs[1,j]
    def diff(tA,yA,tB,yB):
        n=min(len(tA),len(tB)); dd=(yA[:9,:n]-yB[:9,:n]).reshape(3,3,n); return tA[:n],np.sqrt((dd**2).sum(1)).max(0)
    t1,y1=d[f'c{c:g}_o1_t'],d[f'c{c:g}_o1_y']; t2,y2=d[f'c{c:g}_o2_t'],d[f'c{c:g}_o2_y']
    tt,dd=diff(t1,y1,tN,yN); ax2.plot(tt[1:],dd[1:],color=C1,lw=1.6,label='|1PN − Newton|')
    tt,dd=diff(t2,y2,t1,y1); ax2.plot(tt[1:],dd[1:],color=C2,lw=1.6,label='|2PN − 1PN|')
    ax2.set_yscale('log'); ax2.set_xlabel('時間 t'); ax2.set_ylabel('位置の差（3 体の最大）'); ax2.set_ylim(1e-13,30)
    ax2.legend(loc='lower right',fontsize=9,bbox_to_anchor=(1.0,0.02))
    for o,tt_ in ((1,t1),(2,t2)):
        if tt_[-1]<tN[-1]-1e-6: ax2.axvline(tt_[-1],color=(C1 if o==1 else C2),lw=0.8,ls=':'); ax2.text(tt_[-1],3.0,f' {o}PN: v > c で停止',fontsize=8,color='#666666',va='bottom')
fig.suptitle(f'ピタゴラス 3 体問題（G = 1，質量 3・4・5，t ≤ {tN[-1]:g}）：Newton・1PN・2PN の軌道と，次数間の位置の差',fontsize=12)
fig.savefig(out,dpi=120)
