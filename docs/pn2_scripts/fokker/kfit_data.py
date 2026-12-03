import numpy as np, pickle
from kint import K
from multiprocessing import Pool
rng=np.random.default_rng(11)
def one(seed):
    r=np.random.default_rng(seed)
    P=r.normal(size=(3,3))*1.5
    x=np.linalg.norm(P[0]-P[1]); y=np.linalg.norm(P[0]-P[2]); z=np.linalg.norm(P[1]-P[2])
    if min(x,y,z)<0.4: return None
    return (x,y,z,K(P[0],P[1],P[2],nr=110,nth=80,nph=110))
if __name__=='__main__':
    with Pool(4) as p: res=[r for r in p.map(one,range(260)) if r is not None]
    pickle.dump(np.array(res),open('kdata.pkl','wb')); print(len(res))
