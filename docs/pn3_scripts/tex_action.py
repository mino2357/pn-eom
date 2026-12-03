# LaTeX form of the invariant decomposition (output of invariants.py).  Usage: python3 tex_action.py inv.pkl n
import pickle, re, sys
inv=pickle.load(open(sys.argv[1],'rb')); n=int(sys.argv[2])
def tex(lab):
    und=[]; der=[]; nV=0
    for f in lab.split(' * '):
        m=re.match(r'(d_(\w) )?(\w)(_(\w+))?$',f); d,base,idx=m.group(2),m.group(3),m.group(5)
        b={'V':'V','R':'\\hat R','W':'\\hat W'}[base]+('_{%s}'%idx if idx else '')
        if d: der.append('\\partial_%s %s'%(d,b))
        elif base=='V' and not idx: nV+=1
        else: und.append(b)
    pre=(['V' if nV==1 else 'V^%d'%nV] if nV else [])+und
    return ''.join(pre)+('\\,' if pre else '')+''.join(der)
s=[]
for f,lab in inv[n]:
    c=int(f) if f.denominator==1 else f
    s.append(('+' if c>0 else '-')+str(abs(c))+tex(lab))
print('\\\\\n&'.join(' '.join(s[i:i+4]) for i in range(0,len(s),4)))
