"""All inputs covariant. Sparse increasing form slots, full rank-two arrays as dicts."""
from itertools import permutations, combinations
from math import prod
from functools import cache
from fractions import Fraction as Q
axes=range(11)
def frame(split=False):
    global g,eta
    g=(-1,1,-1 if split else 1)+(1,)*8
    eta={(i,i):g[i] for i in axes}
frame()
def sign(t):
    return (-1)**sum(a>b for a,b in combinations(t,2))
@cache
def merge(a,b):
    if set(a).intersection(b):return (),0
    return tuple(sorted(a+b)),sign(a+b)
def wedge(A,B):
    r={}
    for a,x in A.items():
        for b,y in B.items():
            u,v=merge(a,b)
            if v:r[u]=r.get(u,0)+v*x*y
    return {k:v for k,v in r.items() if v}
def dual(A):
    # J = *(Fi ^ Fj). In split basis dx^2 -> i dx^2, return J/i.
    r={}
    for a,x in A.items():
        b=tuple(i for i in axes if i not in a)
        r[b]=-sign(b+a)*prod(g[i] for i in b)*x
    return r
def add(*l):
    r={}
    for a in l:
        for k,x in a.items():r[k]=r.get(k,0)+x
    return {k:v for k,v in r.items() if v}
def mul(c,a):return {k:c*v for k,v in a.items() if c*v}
def pair(a,b):
    return sum(prod(g[i] for i in k)*v*b[k] for k,v in a.items() if k in b)
def vec(p):return {(i,):v for i,v in enumerate(p) if v}
def outer(a,b):return {i+j:x*y for i,x in a.items() for j,y in b.items()}
def trans(A):return {(j,i):x for (i,j),x in A.items()}
def slots(A):
    r={}
    for a,x in A.items():
        for j,i in enumerate(a):r.setdefault(a[:j]+a[j+1:],{})[i]=x*(-1)**j
    return r
def stress(A,B):
    a,b=slots(A),slots(B)
    M={}
    for k in a.keys()&b.keys():
        s=prod(g[i] for i in k)
        for i,x in a[k].items():
            for j,y in b[k].items():M[i,j]=M.get((i,j),0)+s*x*y
    return add(M,trans(M),mul(-pair(A,B),eta))
def dot(A,v):
    r={}
    for (i,j),x in A.items():
        if (j,) in v:r[i,]=r.get((i,),0)+g[j]*x*v[j,]
    return {k:v for k,v in r.items() if v}
def bil(A,u,v):return pair(u,dot(A,v))
def D(A,J):
    return add(*[{(i,):prod(g[x] for x in k)*J[k]*v for i,v in a.items()}
                 for k,a in slots(A).items() if k in J])
def R(q,h,u,v,T):
    # R_abcd u^a v^c T^bd (T need not be symmetric)
    x,y=pair(q,u),pair(q,v)
    return Q(1,2)*(x*y*pair(h,T)-x*bil(h,dot(T,q),v)
                    -y*bil(h,u,dot(trans(T),q))+bil(T,q,q)*bil(h,u,v))
def odd(q,h,p,F,check=False):
    """Geometric hCCC polarized quartic / b4, q incoming. Formal F=p wedge C."""
    out=tree=0
    d=[]
    s=[-2*pair(q,a) for a in p]
    for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
        K=add(p[j],p[k])
        J=dual(wedge(F[j],F[k]))
        T=stress(F[i],wedge(K,J))
        d.append(D(F[i],J))
        if check:assert dot(T,q)==mul(s[i],d[i])
        tree-=s[j]*s[k]*pair(h,T)
        out-=8*R(q,h,p[j],p[k],T)
    assert not add(*d)
    for i,j,k in permutations(range(3)):
        out-=Q(16,3)*R(q,h,p[i],p[j],outer(p[k],d[k]))
    if check:assert out==tree,(out,tree)
    return out
def four(p,F):
    """C4 section of 190 (C5), using pair sums also off shell."""
    z=0
    for i,j,k in [(1,2,3),(2,3,1),(3,1,2)]:
        a,b=stress(F[0],F[i]),stress(F[j],F[k])
        N=pair(a,b)-Q(1,9)*pair(a,eta)*pair(b,eta)
        N-=2*pair(wedge(F[0],F[i]),wedge(F[j],F[k]))
        z-=N*prod(pair(v,v) for v in (add(p[0],p[j]),add(p[0],p[k])))
    return z
def subtract(p,blades,shift=False):
    F=[wedge(v,{a:1}) for v,a in zip(p,blades)]
    assert not add(*p) and all(not pair(v,v) for v in p)
    metric=form=0
    for i,j in combinations(range(5),2):
        rest=[a for a in range(5) if a not in (i,j)]
        q=add(p[i],p[j])
        q2=pair(q,q)
        assert q2
        T=stress(F[i],F[j])
        assert not dot(T,q)
        h=mul(Q(-1,q2),add(T,mul(-Q(1,9)*pair(T,eta),eta)))
        J=dual(wedge(F[i],F[j]))
        if shift:
            h=add(h,outer(q,p[i]),outer(p[i],q))
        l=[p[a] for a in rest]
        f=[F[a] for a in rest]
        if h:metric+=odd(q,h,l,f)
        if J:form+=four([q]+l,[mul(Q(-1,q2),wedge(q,J))]+f)
    return metric,form
if __name__=='__main__':
    p=list(map(vec,[(-1,1,0),(-1,-1,0),(1,0,1),(1,0,-1)]))
    for (a,b),*c in [((2,8),(6,8,9),(3,5,8),(4,7,10)),((3,8),(3,4,10),(3,5,9),(1,6,7)),((3,4),(2,3,5),(3,6,7),(8,9,10))]:
        f=[wedge(v,{u:1}) for v,u in zip(p[1:],c)]
        h={(a,b):1,(b,a):1}
        ans=odd(p[0],h,p[1:],f,True)
        assert ans==(16 if b==8 else -16)
        assert not odd(p[0],add(outer(p[0],p[1]),outer(p[1],p[0])),p[1:],f,True)
        assert odd(p[0],h,p[1:],[mul(-1,f[0]),*f[1:]])==-ans
        print('odd',ans)
    bs=[(8,9,10),(4,5,10),(6,7,8),(7,8,9),(7,9,10)]
    for P,y in [([(15,0,0,15),(15,0,0,-15),(-5,-5,0,0),(-12,0,-12,0),(-13,5,12,0)],-12101400000),
                ([(8,0,0,8),(8,0,0,-8),(-6,-6,0,0),(-5,3,-4,0),(-5,3,4,0)],-95944704)]:
        p=list(map(vec,P))
        m,u=subtract(p,bs)
        assert (m,u)==subtract(p,bs,True)
        print('C5 physical, metric, form, residual',y,m,u,y-m-u)
