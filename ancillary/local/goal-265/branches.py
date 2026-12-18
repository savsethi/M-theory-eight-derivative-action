"""Einstein/SL(3) proper two-color currents on the rank-four chart, through order five."""
from pathlib import Path
import os,sys,json
import numpy as np
from flint import fmpq as Q
from itertools import combinations
from functools import cache
P=Path(os.environ.get('P',Path(__file__).resolve().parents[1]))
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'goal-257'))
import currents as C
C.Q=Q
C.frame(True)
eta=np.diag(np.array([-1,1,-1,1],dtype=object))
half=Q(1,2)
def v4(l,r):
    a,b,c,d=[Q(x*y,2) for x in l for y in r]
    return np.array([-a-d,b+c,b-c,a-d],dtype=object)
def plus(*args):
    z={}
    for a in args:
        for i,v in a.items():z[i]=z[i]+v if i in z else v
    return z
def scale(a,c):return {i:v*c for i,v in a.items()}
def prod(a,b,n,op=lambda u,v:u*v):
    out={}
    for i,x in a.items():
        for j,y in b.items():
            k=i|j
            if i&j or k.bit_count()>n:continue
            v=op(x,y)
            out[k]=out[k]+v if k in out else v
    return out
def degree(a,n):return {i:x for i,x in a.items() if i.bit_count()==n}
def jet(X,Y,k,h):
    # W=x dy-y dx. F=2 sum (x^2+y^2)^(j-1)/(2j+2)!
    def diff(x):return {i:k[i]*v for i,v in x.items()}
    dx,dy=diff(X),diff(Y)
    r=plus(prod(X,X,4),prod(Y,Y,4))
    W=plus(prod(X,dy,4),scale(prod(Y,dx,4),-1))
    fw=plus(scale(W,Q(1,12)),scale(prod(r,W,4),Q(1,360)))
    he={i:v@eta for i,v in h.items()}
    tr={i:v.trace()*half for i,v in he.items()}
    square=prod(he,he,4,np.matmul)
    vol=plus({0:Q(1)},tr,scale(prod(tr,tr,4),half),{i:-v.trace()/4 for i,v in square.items()})
    inv=plus({0:eta},{i:-eta@v for i,v in he.items()},{i:eta@v for i,v in square.items()})
    H=prod(vol,inv,4)
    def raiseD(a):return prod(H,a,5,np.matmul)
    W2=prod(W,raiseD(W),4,np.dot)
    def eom(X,Y,dx,dy,sgn):
        flux=raiseD(plus(dx,scale(prod(Y,fw,5),-sgn)))
        return plus({i:k[i]@a for i,a in flux.items()},scale(prod(dy,raiseD(fw),5,np.dot),-sgn),
                    scale(prod(X,W2,5),-Q(1,360)))
    return eom(X,Y,dx,dy,1),eom(Y,X,dy,dx,-1),dx,dy,r,W,fw,H
def einstein(j,k,h):
    _,_,dx,dy,r,W,fw,H=j
    rhs=scale(plus(prod(dx,dx,4,np.outer),prod(dy,dy,4,np.outer),prod(W,fw,4,np.outer)),half)
    # Gamma^a_bc
    d={i:np.multiply.outer(k[i],v) for i,v in h.items()}
    lower={i:(v.transpose(1,0,2)+v.transpose(1,2,0)-v)*half for i,v in d.items()}
    gamma=prod(plus({0:eta},{i:-eta@v@eta for i,v in h.items()}),lower,4,
               lambda u,v:(u@v.reshape(4,16)).reshape(4,4,4))
    linear={i:np.tensordot(k[i],v,axes=1)-np.outer(k[i],np.trace(v)) for i,v in gamma.items()}
    def gg(A,B):
        return np.tensordot(np.trace(A),B,axes=1)-np.tensordot(A,B,axes=([0,1],[1,0]))
    return plus(linear,prod(gamma,gamma,4,gg),scale(rhs,-1))
def solve(p):
    k={i:sum(p[j] for j in range(8) if i>>j&1) for i in range(1,256)}
    assert not any(k[255])
    sq={i:v@eta@v for i,v in k.items()}
    assert all(bool(x)==(2<=i.bit_count()<=6) for i,x in sq.items())
    X={1<<i:Q(1) for i in range(4)}
    Y={1<<i:Q(1) for i in range(4,8)}
    h={}
    for n in (2,4):
        residual=degree(einstein(jet(X,Y,k,h),k,h),n)
        for i,v in residual.items():
            h[i]=v*(2/sq[i])
            assert not any(h[i]@eta@k[i]-k[i]*((eta@h[i]).trace()*half))
        j=jet(X,Y,k,h)
        assert all(not v.any() for v in degree(einstein(j,k,h),n).values())
        for scalar,E in zip((X,Y),j[:2]):
            scalar.update({i:-v/sq[i] for i,v in degree(E,n+1).items()})
    ex,ey,dx,dy,r,W,fw,H=jet(X,Y,k,h)
    assert not any(ex.values()) and not any(ey.values())
    # Goal 208 Cholesky reconstruction
    one={0:Q(1)}
    sn=plus(one,scale(r,Q(1,6)),scale(prod(r,r,4),Q(1,120)))
    def ax(x):
        xx=prod(x,x,4)
        d=prod(xx,plus({0:half},scale(r,Q(1,24))),4)
        return prod(x,prod(sn,plus(one,scale(d,-1),prod(d,d,4)),4),5)
    A,B=ax(X),ax(Y)
    def d(a):return {i:v*k[i] for i,v in a.items()}
    sigma=scale(prod(prod(X,Y,2),plus(prod(X,X,2),scale(prod(Y,Y,2),-1)),4),Q(1,8))
    ds=plus(d(sigma),scale(prod(A,d(B),4),-half),scale(prod(B,d(A),4),half))
    Z=prod(H,plus(ds,scale(prod(r,ds,4),half)),4,np.matmul)
    assert all(not k[i]@v for i,v in Z.items())
    F={}
    for field,blade in [(A,(8,9,10)),(B,(4,5,6))]:
        for i,x in field.items():
            if x:F[i]=C.wedge(C.vec(k[i]*x),{blade:1})
    # strip i from F_ext in transformed coframe, coordinate volume has factor -i.
    for i,v in Z.items():
        if any(v):F[i]={tuple(b for b in (0,1,2,3,7) if a!=b):(-1)**(a+1)*x for a,x in enumerate(v) if x}
    for i,f in F.items():
        assert not C.wedge(C.vec(k[i]),f)
        if i.bit_count()==2:
            a,b=[1<<j for j in range(8) if i>>j&1]
            assert f==C.mul(-1/sq[i],C.wedge(C.vec(k[i]),C.dual(C.wedge(F[a],F[b]))))
    # Undo 5D Einstein rescaling and Cholesky factors, in coordinate metric.
    def logD(x):
        xx=prod(x,x,4)
        return plus(scale(xx,half),scale(prod(xx,r,4),Q(1,24)),scale(prod(xx,xx,4),-Q(1,8)))
    a,b=logD(X),logD(Y)
    def expm(u):return plus(u,scale(prod(u,u,4),half))
    ext=expm(scale(plus(a,b),Q(1,3)))
    ba=expm(plus(scale(a,Q(-2,3)),scale(b,Q(1,3))))
    bb=expm(plus(scale(b,Q(-2,3)),scale(a,Q(1,3))))
    base=plus(h,prod(ext,h,4),{i:eta*v for i,v in ext.items()})
    full={}
    for i,m in base.items():
        z={(s,t):m[s,t] for s in range(4) for t in range(4) if m[s,t]}
        for j in range(4,11):
            v=(bb if j<7 else ba if j>7 else ext).get(i,0)
            if v:z[j,j]=v
        if z:full[i]=z
    for i,v in degree(full,2).items():
        a,b=[1<<j for j in range(8) if i>>j&1]
        T=C.stress(F[a],F[b])
        assert v==C.mul(-1/sq[i],C.add(T,C.mul(-Q(1,9)*C.pair(T,C.eta),C.eta)))
    return {i:C.vec(v) for i,v in k.items()},F,full,A,B
def panel(n):
    samples=json.loads((P/'goal-208/primary-evidence.json').read_text())['physical_panel']['fixtures']
    s=samples[n%2]['spinors']
    p=[v4(l,r) for l,r in zip(s['angle'],s['square'])]
    if n==2:p[0],p[4]=p[4],p[0]
    return p
if __name__=='__main__':
    for i in range(3):
        k,F,h,A,B=solve(panel(i))
        print(i,'nonzero strength branches', [len(degree(F,j)) for j in range(1,6)],B[19])
def check3(k,A,B):
    for tri in combinations(range(8),3):
        equal=len({i//4 for i in tri})==1
        i,j,l=sorted(tri,key=lambda t:sum(t//4!=u//4 for u in tri))
        x,y,z=[C.pair(k[1<<a],k[1<<b]) for a,b in [(i,j),(i,l),(j,l)]]
        s=x+y+z
        v=-4-(x*y/z+x*z/y+y*z/x)/s if equal else (2*x+y+z-2*y*z/x)/(2*s)
        assert (A,B)[l//4][sum(1<<a for a in tri)]*2==v
def partitions(mask,n):
    if n==1:
        yield (mask,)
        return
    j=mask
    while j:
        if j&(mask&-mask) and (mask^j).bit_count()>=n-1:
            for a in partitions(mask^j,n-1):yield (j,)+a
        j=(j-1)&mask
def center(k,F):
    from collections import Counter
    total=Counter()
    counts=Counter()
    for blocks in partitions(255,4):
        if any(i not in F for i in blocks):continue
        profile=''.join(map(str,sorted([i.bit_count() for i in blocks],reverse=True)))
        phase=(-1)**(sum(i.bit_count()%2==0 for i in blocks)//2)
        v=C.four([k[i] for i in blocks],[F[i] for i in blocks])
        total[profile]+=v*phase
        counts[profile]+=1
    return dict(sorted(total.items())),dict(sorted(counts.items()))
if __name__=='__main__':
    for n in range(3):
        p=panel(n)
        k,F,h,A,B=solve(p)
        check3(k,A,B)
        v,cnt=center(k,F)
        print('panel',n,'partitions',cnt)
        print('C4 / b4', {a:str(b) for a,b in v.items()},'sum',sum(v.values()),flush=True)
        if n==0:
            v2,_=center(*solve([2*q for q in p])[:2])
            assert all(256*v[i]==v2[i] for i in v)
