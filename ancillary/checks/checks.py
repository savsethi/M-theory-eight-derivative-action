"""Check A precomparison via a different contraction method and producer's sparse engine."""
from fr import *
from density import contract as sparse   # shared producer code in goal-271/A
from math import factorial
import numpy as np
def explicit_metric(sig,planes):
    # Use actual mostly plus skew matrices with one raised index.
    A=np.zeros((len(planes),11,11),dtype=np.int64)
    for i,((a,b),k) in enumerate(planes):
        A[i,a,b],A[i,b,a]=sig[a],-sig[b]
    pair=A[:,None]@A[None,:]
    double=pair.trace(axis1=2,axis2=3)
    single=(pair.reshape(len(A)**2,121)@pair.swapaxes(-1,-2).reshape(len(A)**2,121).T).reshape((len(A),)*4)
    tt=L=0
    for I in product(range(len(A)),repeat=4):
        a,b,c,d=I
        t=8*int(single[a,b,c,d]+single[a,c,b,d]+single[a,c,d,b])
        t-=2*int(double[a,b]*double[c,d]+double[a,c]*double[b,d]+double[a,d]*double[b,c])
        weight=prod(planes[i][1] for i in I)
        if t:tt+=t*t*weight
        u=set(v for i in I for v in planes[i][0])
        if len(u)==8:L+=16*weight*prod(sig[v] for v in u)
    return tt,L
def arrays(k,h,elec=True):
    sig=tuple(-1 if i==(0 if elec else 4) else 1 for i in range(11))
    planes=[((a,b),(k if b<4 else h)*sig[a]*sig[b]) for a,b in combinations(range(11),2) if (a<4)==(b<4)]
    R={}
    for (a,b),w in planes:
        R[a,b,a,b]=R[b,a,b,a]=w
        R[a,b,b,a]=R[b,a,a,b]=-w
    G={I:6*prod(I[b]-I[a] for a,b in combinations(range(4),2))//12 for I in permutations(range(4))}
    return R,G,sig,planes
def check(k,h,elec):
    R,G,sig,planes=arrays(k,h,elec)
    x=-36 if elec else 36
    print('K4,K7,x',k,h,x)
    tt,L=explicit_metric(sig,planes)
    assert (tt,L)==metric(k,h)
    print('trace match',tt,L)
    total=Q(tt+4*L,96)
    for r,table in rows.items():
        vector=[]
        for j,(w,q) in enumerate(table):
            b=sparse(w,[R]*r+[G]*(8-2*r),sig)
            a=term(w,r,k,h,x)
            assert b==a,(r,j,w,a,b)
            vector.append(b*q)
        print('R power',r,'matched',len(vector),'subtotal',sum(vector))
        total+=sum(vector)
    print('sum',total)
    return total
if __name__=='__main__':
    assert check(-4,1,True)==82944
    check(2,-3,False)
