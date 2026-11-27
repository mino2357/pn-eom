"""Figure: Pythagorean problem at 2PN, orbit and drift of the ten Noether quantities.
Usage: python3 plot_noether_2pn.py data.npz fig.png c_orbit c1 c2 ..."""
import sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':['DejaVu Sans','WenQuanYi Zen Hei'],'mathtext.fontset':'dejavusans','axes.spines.top':False,
                     'axes.spines.right':False,'axes.grid':True,'grid.color':'#e6e6e6','grid.linewidth':0.6,'axes.axisbelow':True})
d=np.load(sys.argv[1]); co=sys.argv[3]; cs=sys.argv[4:]
BODY=['#257de0','#f47230','#00b894']; ORD=['#84b9f3','#338ced','#1b64be','#0e3d7e']
fig=plt.figure(figsize=(13.5,6.6),constrained_layout=True); gs=fig.add_gridspec(2,4)
ax=fig.add_subplot(gs[:,:2])
yN=d['N_y'][:9].reshape(3,3,-1); y2=d[f'c{co}_y'][:9].reshape(3,3,-1)
for a in range(3):
    ax.plot(yN[a,0],yN[a,1],color='#9c9c9c',lw=1.0,label='Newton' if a==0 else None)
    ax.plot(y2[a,0],y2[a,1],color=BODY[a],lw=1.3,label=f'2PN，c = {co}：質量 {(3,4,5)[a]}')
    ax.plot(*yN[a,:2,0],'o',color=BODY[a],ms=6)
ax.set_aspect('equal'); ax.set_xlabel('x'); ax.set_ylabel('y'); ax.legend(fontsize=9,loc='upper left')
ax.set_title(f'ピタゴラス 3 体問題（G = 1，t ≤ {d["N_t"][-1]:g}）：Newton と 2PN',fontsize=11)
for i,(q,lab) in enumerate([('E','エネルギー E'),('P','運動量 P'),('J','角運動量 J'),('K','重心積分 K = G − Pt')]):
    b=fig.add_subplot(gs[i//2,2+i%2])
    for c,col in zip(cs,ORD):
        t=d[f'c{c}_t']; Q=d[f'c{c}_{q}']; dq=np.abs(Q-Q[0]) if Q.ndim==1 else np.linalg.norm(Q-Q[0],axis=1)
        b.semilogy(t[1:],np.maximum(dq[1:],1e-16),color=col,lw=1.2,label=f'c = {c}')
    b.set_title(f'{lab} の初期値からのずれ',fontsize=10); b.set_ylim(1e-13,1e2)
    if i>=2: b.set_xlabel('時間 t')
    if i==0: b.legend(fontsize=8,loc='upper left',ncol=2)
fig.suptitle('2PN の流れに沿った 10 個の Noether 量：初期値からのずれは最初の近接遭遇（t ≈ 1.88）で段差状に増える',fontsize=11.5)
fig.savefig(sys.argv[2],dpi=140)
for q in 'EPJK':
    v=[]
    for c in cs:
        Q=d[f'c{c}_{q}']; v.append((np.abs(Q-Q[0]) if Q.ndim==1 else np.linalg.norm(Q-Q[0],axis=1)).max())
    print(q,' '.join(f'{x:.2e}' for x in v),' ratios',' '.join(f'{a/b:.0f}' for a,b in zip(v[:-1],v[1:])))
