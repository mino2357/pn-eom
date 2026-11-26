from pf_bipolar import *
# d_{1i} d_{2j} g contracted with (3 n1 n1 - delta) and (3 n2 n2 - delta); r12=1
mu12=mu1; n2n12=mu2
def ddg_contract(nA_dot_n12, nA_dot_n1, nA_dot_n2):
    # T = d1i d2j g (3 nA^i nA^j - delta_ij)
    # d1i d2j g = -(delta_ij - n12^i n12^j)/S + (n12-n1)^i (n2+n12)^j / S^2
    first=-(3*(1-nA_dot_n12**2)-(3-1))/S
    a_=(nA_dot_n12-nA_dot_n1)   # (n12-n1).nA
    b_=(nA_dot_n2+nA_dot_n12)   # (n2+n12).nA
    tr_=(n2n12+1-n1n2-mu1)      # (n12-n1).(n2+n12)
    second=(3*a_*b_-tr_)/S**2
    return first+second
SA=(1-3*n1n2**2)/(4*r1**3*r2**2)
SB=(1-3*n1n2**2)/(4*r1**2*r2**3)
SC=ddg_contract(mu1,1,n1n2)/r1**3
SD=ddg_contract(n2n12,n1n2,1)/r2**3
res={}
for name,Sx in [('A',SA),('B',SB),('C',SC),('D',SD)]:
    val,logs=pf(sp.cancel(Sx*mu1/r1**2))
    I=-val/(4*mp.pi)
    res[name]=I
    print(name, I, mp.identify(I), logs, flush=True)
