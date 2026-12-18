"""Signed five-point hhhCC stationary insertion. Python 3.11+, python-flint, numpy.
Run directly in fresh process from project, no args.
"""
from pathlib import Path
from collections import Counter
from itertools import combinations, permutations, product
import sys
from flint import fmpq as Q
P=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(P/'goal-265'),str(P/'goal-257')]
from mixed import combine, schema, patterns, weights, curvature
from currents import add, mul, outer, trans, wedge, vec, pair, stress, dot, sign, axes, eta, g
assert g[2]==-1
half=Q(1,2)
def contract(u,A,v,B):return combine((u,A),(v,B))[1]
def gamma(p,h):
    t=Counter()
    for (a,),x in p.items():
        for (b,c),y in h.items():
            t[c,a,b]+=x*y*half
            t[c,b,a]+=x*y*half
            t[a,b,c]-=x*y*half
    return add(t)
def dg(p,F):
    return {(a,)+v:x*y*sign(v) for (a,),x in p.items() for u,y in F.items() for v in permutations(u)}
def conn(G,F):
    # -sum Gamma^b_ma F_...b... in sorted form slots.
    t=Counter()
    for (b,m,a),x in G.items():
        for u,y in F.items():
            if b not in u: continue
            v=tuple(a if j==b else j for j in u)
            if len(set(v))==4:t[m,tuple(sorted(v))]-=sign(v)*g[b]*x*y
    return add(*(dg({(m,):1},{u:x}) for (m,u),x in t.items() if x))
def act(h,T,weight):
    out=Counter()
    for (i,j),v in h.items():
        for u,x in T.items():
            for n,k in enumerate(u):
                if k==j:out[u[:n]+(i,)+u[n+1:]]+=weight*v*g[j]*x
    return add(out)
def nonlin(X,Y):
    # R_abcd has +(Gamma_ac Gamma_bd - Gamma_ad Gamma_bc) after i^2.
    t=contract('eac',X,'ebd',Y)
    z=Counter()
    for (a,c,b,d),v in t.items():
        z[a,b,c,d]+=v
        z[b,a,c,d]-=v
        z[a,b,d,c]-=v
        z[b,a,d,c]+=v
    return add(z)
def ricci(T,h=eta):return contract('abcd',T,'ac',h)
def hpair(p,X,R,h,Y,S,k):
    U=nonlin(X,Y)
    rhs=add(ricci(U),mul(-1,ricci(S,h)),mul(-1,ricci(R,k)))
    a=mul(-2/pair(p,p),rhs)
    assert not add(ricci(curvature(p,a)),rhs)
    return curvature(p,a),U
def cpair(p,h,F):
    # linear variation of sqrt|g| G^{abcd}, lowered with eta
    A=Counter()
    for (i,j),v in h.items():
        for u,x in F.items():
            if j not in u:continue
            w=tuple(i if k==j else k for k in u)
            if len(set(w))==4:A[tuple(sorted(w))]-=sign(w)*v*g[j]*x
    D=add(A,mul(half*pair(h,eta),F))
    B=Counter()
    for u,x in D.items():
        for j,i in enumerate(u):
            B[u[:j]+u[j+1:]]+=(-1)**j*p.get((i,),0)*g[i]*x
    return wedge(p,mul(-1/pair(p,p),B))
def mix(r,s,f,k):
    z=0
    for a,w in weights.items():
        t=patterns[a-1]
        i,j,l=schema(t)
        for x,y in ((r,s),(s,r)):
            for b,c in ((f,k),(k,f)):
                u=list(zip(t,(x,y,b,c)))
                X=combine(u[0],u[i])
                if not X[1]:continue
                Y=combine(u[j],u[l])
                if Y[1]:z+=w*combine(X,Y)[1].get((),0)
    return z/ Q(96)
def matrix(A):return add({(i,j):x*g[i] for (i,j),x in A.items()},{(j,i):-x*g[j] for (i,j),x in A.items()})
def matmul(a,b):
    t=Counter()
    for (i,j),x in a.items():
        for (k,l),y in b.items():
            if j==k:t[i,l]+=x*y
    return add(t)
def tr(a):return sum(x for (i,j),x in a.items() if i==j)
def t8(a,b,c,d):
    z=0
    for u,v,w in [(b,c,d),(c,b,d),(b,d,c)]:
        xy,zw=matmul(a,u),matmul(v,w)
        z+=8*tr(matmul(xy,zw))
    for u,v,w in [(b,c,d),(c,b,d),(d,b,c)]:
        z-=2*tr(matmul(a,u))*tr(matmul(v,w))
    return z
def dyads(p,h):
    v={i:wedge(p,{(i,):1}) for i in axes}
    return [(x*half,v[i],v[j]) for (i,j),x in h.items() if v[i] and v[j]]
def metric(q,h,d):
    # d lists the three external curvature dyad decompositions. The fourth
    # linear curvature has a common momentum, so L4 vanishes by conservation.
    v={i:matrix(wedge(q,{(i,):1})) for i in axes}
    z=0
    for (a,A,B),(b,C,D),(c,E,F) in product(*d):
        l,r=[tuple(map(matrix,f)) for f in [(A,C,E),(B,D,F)]]
        U={i:t8(*l,v[i]) for i in {i for i,j in h}}
        V={j:t8(*r,v[j]) for j in {j for i,j in h}}
        z+=a*b*c*sum(x*U[i]*V[j] for (i,j),x in h.items())
    return z/Q(8)
def ledger(p,h,blades,d,full=False):
    assert not add(*p) and all(not pair(a,a) for a in p)
    assert all(pair(a,b) for a,b in combinations(p,2))
    assert all(not pair(a,eta) and not dot(a,b) for a,b in zip(h,p))
    F={i:wedge(p[i],u) for i,u in enumerate(blades,3)}
    J={i:dg(p[i],F[i]) for i in F}
    X=[gamma(a,b) for a,b in zip(p,h)]
    R=[curvature(a,b) for a,b in zip(p,h)]
    for i in range(3):
        z=Counter()
        for x,A,B in d[i]:
            z.update(mul(x,outer(add(A,mul(-1,trans(A))),add(B,mul(-1,trans(B))))))
        assert add(z)==R[i]
    pairs={}; tail=Counter()
    for i,j in combinations(range(5),2):
        q=add(p[i],p[j])
        if j<3:
            k=3-i-j
            U,V=hpair(q,X[i],R[i],h[i],X[j],R[j],h[j])
            def term(A):return mix(A,R[k],J[3],J[4])
            val=term(U)
            tail['connection_R']+=term(V)
            tail['frame_R']+=term(add(act(h[i],R[j],-half),act(h[j],R[i],-half)))
        elif i<3:
            other=[A for k,A in enumerate(R) if k!=i]
            def term(A):return mix(*other,A,J[7-j])
            val=term(dg(q,cpair(q,h[i],F[j])))
            tail['connection_G']+=term(conn(X[i],F[j]))
            tail['frame_DG']+=term(act(h[i],J[j],-half))
        else:
            T=stress(F[i],F[j])
            assert not dot(T,q)
            a=mul(-1/pair(q,q),add(T,mul(-pair(T,eta)/9,eta)))
            val=metric(q,a,d)
        pairs[str(i)+str(j)]=val
    tail['volume']=0
    return pairs,dict(tail),sum(pairs.values())+sum(tail.values())
def br(a,b):return a[0]*b[1]-b[0]*a[1]
def v4(l,r):
    a,b,c,d=[Q(x*y)/2 for x in l for y in r]
    return vec([-a-d,b+c,b-c,a-d])
cases=[([(1,0),(2,1),(1,1),(1,3),(2,-3)],[(3,2),(1,4),(5,7)]),
       ([(1,2),(1,-2),(3,1),(2,1),(-1,3)],[(2,5),(1,3),(3,-2)])]
targets=[(Q(-1051667,3),Q(-1385500991471104,50537381895)),(Q(2346762375,343),Q(3195799637080,727121241))]
def spinors(n):
    L,R=cases[n]
    return L,R+[tuple(-sum(br(l,L[7-i])*r[k] for l,r in zip(L,R))/Q(br(L[i],L[7-i])) for k in range(2)) for i in (3,4)]
def waves(n,mode,ref=(1,5)):
    L,R=spinors(n)
    p=list(map(v4,L,R))
    for i,j in combinations(range(5),2):assert -2*pair(p[i],p[j])==br(L[i],L[j])*br(R[i],R[j])
    h=[];d=[]
    for i,a in enumerate(mode):
        l,r=L[i],R[i]
        e=mul(1/Q(br(r,ref)),v4(l,ref)) if a=='-' else mul(1/Q(br(ref,l)),v4(ref,r))
        h.append(mul(2,outer(e,e)))
        f=wedge(p[i],e)
        d.append([(Q(1),f,f)])
    return p,h,[{(8,9,10):1}]*2,d
if __name__=='__main__':
    for n in range(2):
        for mode in ['-++','--+','+++','---']:
            p,h,b,d=waves(n,mode,(1,5))
            pairs,tail,t=ledger(p,h,b,d)
            print(n,mode,pairs,tail,t,flush=True)
            if mode in ['-++','--+']:print('ratio',targets[n][mode.count('-')-1]/t,flush=True)

