"""Rank test of every GL(d) block of the neutral bosonic-anchor Ward map."""
import numpy as np
import itertools as it
from math import prod,comb
from fractions import Fraction
from flint import nmod_mat
from random import Random
from functools import cache
import sys
p=int(sys.argv[1]) if len(sys.argv)>1 else 1009
assert p in (1009,2017)
def det(M):
    if len(M)==1:return M[0,0]
    return sum((-1)**j*M[0,j]*det(np.delete(M[1:],j,axis=1)) for j in range(len(M)))%p
def kinematics(n):
    d=n-4
    w=pow(11 if p==1009 else 5,(p-1)//n,p)
    assert len({pow(w,i,p) for i in range(n)})==n
    U=np.array([[pow(w,j*i,p) for j in (1,2,0,*range(3,n-2))]for i in range(n)],dtype='int64')
    rng=Random(n)
    for _ in range(3):
        v=np.array([rng.randrange(p) for _ in range(n)])
        U=(U-2*np.outer(v,(v@U)%p)*pow(int(v@v),-1,p))%p
    L=U[:,:2]
    assert not (L.T@U%p).any()
    assert nmod_mat(U.tolist(),p).rank()==n-2
    charts=[]
    for a,b in it.combinations(range(n),2):
        B=L[[a,b]]
        inv=np.array([[B[1,1],-B[0,1]],[-B[1,0],B[0,0]]])*pow(int(det(B)),-1,p)%p
        R=(U[:,2:]-L@inv@U[[a,b],2:])%p
        assert not R[[a,b]].any()
        for J in it.combinations([i for i in range(n) if i not in (a,b)],d):
            assert det(R[list(J)])
            charts.append(R[list(J)])
    rng.shuffle(charts)
    return L,charts
def even(shape,d):
    heights=[sum(r>i for r in shape) for i in range(shape[0])]
    def visit(t,mask):
        if len(t)==len(heights):
            if mask==0:yield tuple(t)
            return
        for col in it.combinations(range(d),heights[len(t)]):
            if t and any(i>j for i,j in zip(t[-1],col)):continue
            yield from visit(t+[col],mask^sum(1<<i for i in col))
    return list(visit([],0))
def test(n):
    d=n-4
    L,charts=kinematics(n)
    print('n',n,'L',L.tolist(),'charts',len(charts),flush=True)
    rng=np.random.default_rng(251+n)
    total=0
    for sh in it.combinations_with_replacement(range(9),d):
        if sum(sh)!=4*d:continue
        shape=sh[::-1]
        D=int(prod(Fraction(sh[j]-sh[i]+j-i,j-i) for i,j in it.combinations(range(d),2)))
        ct=even(shape,d)
        assert ct
        X=rng.integers(0,p,size=(D,d,d))
        rejected=0
        for i in range(D):
            while not nmod_mat(X[i].tolist(),p).det():
                X[i]=rng.integers(0,p,size=(d,d))
                rejected+=1
        def block(M):
            Y=M@X%p
            @cache
            def minor(rows):
                if len(rows)==1:return Y[:,rows[0],0]
                k=len(rows)-1
                return sum((-1)**(j+k)*minor(rows[:j]+rows[j+1:])*Y[:,v,k] for j,v in enumerate(rows))%p
            out=np.ones((len(ct),D),dtype='int64')
            for j in range(len(ct[0])):
                out=out*np.stack([minor(col[j]) for col in ct])%p
            return out
        size=min(len(charts),(D+len(ct)-1)//len(ct)+2)
        data=[]
        while True:
            data.extend(block(M) for M in charts[len(data):size])
            rank=nmod_mat(np.vstack(data).tolist(),p).rank()
            if rank==D or size==len(charts):break
            if size>=70:break
            size=min(2*size,len(charts))
        print(shape,D,len(ct),size,rank,rejected,flush=True)
        assert rank==D
        total+=1
    assert total=={6:5,7:13,8:33}[n]
    print('full',total,flush=True)
if __name__=='__main__':
    for n in (6,7,8):test(n)
