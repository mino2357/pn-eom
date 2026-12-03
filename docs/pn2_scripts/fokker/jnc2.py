# two-body values of  J(bc|df) = Pf int d^3x  d_i(1/r_b) d_j(1/r_c) D_ij(d,f)   (r12=1)
from pf_bipolar import *
mu12=mu1; n2n12=mu2
# D_ij(1,2) = -(delta - n12 n12)/S + (n12-n1)^i (n2+n12)^j / S^2   (r12=1)
def D12(Ai,Aj):
    """contract D_ij(1,2) with A^i B^j given dot products as dict keys: 'AB','An12','Bn12','An1','Bn2' etc."""
    raise NotImplementedError
def contr(An12,Bn12,AB,An1,Bn2):
    # A_i B_j D_ij(1,2):  -(A.B - (A.n12)(B.n12))/S + (A.n12 - A.n1)(B.n2 + B.n12)/S^2
    return -(AB-An12*Bn12)/S+(An12-An1)*(Bn2+Bn12)/S**2
res={}
# (11|22): n1 n1 /r1^4 * (delta - n2 n2)/(4 r2^2)
res['11|22']=pf((1-n1n2**2)/(4*r1**4*r2**2))
# (11|12): n1^i n1^j D_ij(1,2)/r1^4 : A=B=n1
res['11|12']=pf(contr(mu1,mu1,1,1,n1n2)/r1**4)
# (22|12): A=B=n2
res['22|12']=pf(contr(mu2,mu2,1,n1n2,1)/r2**4)
# (12|12): d_i(1/r1) d_j(1/r2) D_ij(1,2) = n1^i n2^j D_ij /(r1^2 r2^2): A=n1,B=n2
res['12|12']=pf(contr(mu1,mu2,n1n2,1,1)/(r1**2*r2**2))
# (12|21): n1^i n2^j D_ji(1,2): A=n2 (first index), B=n1
res['12|21']=pf(contr(mu2,mu1,n1n2,n1n2,n1n2)/(r1**2*r2**2))
for k,(v,l) in res.items():
    print(k, mp.nstr(v/mp.pi,25), mp.identify(v/mp.pi), l, flush=True)
