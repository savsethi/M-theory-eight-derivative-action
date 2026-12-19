"""Exact residues and symmetric interpolation for degree 24."""
from itertools import combinations, product, combinations_with_replacement as cw
from functools import cache
from math import prod, comb
import random
from flint import fmpq as Q, fmpq_mat as M

def bracket(u,v):return u[0]*v[1]-u[1]*v[0]
def add(u,c,v):return (u[0]+c*v[0],u[1]+c*v[1])
def kernel(A,c):
    i,j=A[-2:]
    w=tuple(-sum(a[t]*v for a,v in zip(A,c)) for t in (0,1))
    return c+[bracket(w,j)/bracket(i,j),bracket(i,w)/bracket(i,j)]
def check(L,R):
    n=len(L)
    assert all(sum(x[a]*y[b] for x,y in zip(L,R))==0 for a in range(2) for b in range(2))
    for size in range(2,n//2+1):
        for block in combinations(range(n),size):
            assert sum(bracket(L[i],L[j])*bracket(R[i],R[j]) for i,j in combinations(block,2)),block

br=bracket
def f4(L,R):
    b=br(L[0],L[1])
    f=(br(R[2],R[3])/b)**4
    return f/prod(br(L[0],L[i])*br(R[0],R[i]) for i in (1,2,3)),f

def f5(L,R):
    # Five-point double-copy kernels, exact rationals
    a=lambda i,j:br(L[i],L[j])
    s=lambda i,j:a(i,j)*br(R[i],R[j])
    b,c,d=s(0,1),s(0,2),s(1,2)
    def disk(i,j):
        A,B,C,D,E=(s(k,l) for k,l in ((0,i),(i,j),(j,3),(3,4),(4,0)))
        return C*(-A*(A+2*B+C)+C*D+D**2)+A*E*(A+E),-s(0,j)*s(i,3)*(A+B+C+D+E)
    def pt(i,j,k,l):
        return 1/(a(0,i)*a(i,j)*a(j,k)*a(k,l)*a(l,0))
    x,y=pt(1,2,4,3),pt(2,1,4,3)
    u,v=pt(1,2,3,4),pt(2,1,3,4)
    m,n=b*((c+d)*x+c*y),c*(b*x+(b+d)*y)
    k,l=disk(1,2)
    p,q=disk(2,1)
    return m*u+n*v,-m*(k*u+l*v)-n*(q*u+p*v)

@cache
def channels(n):
    return [k for j in range(2,n//2+1) for k in combinations(range(n),j) if 2*j<n or not k[0]]
def mass(L,R,b):
    return sum(br(L[i],L[j])*br(R[i],R[j]) for i,j in combinations(b,2))
def frame(L,R,seed):
    n=len(L)
    rng=random.Random(seed)
    ss={b:mass(L,R,b) for b in channels(n)}
    assert all(ss.values())
    def gen():
        return kernel(R,[Q(rng.randrange(-43,44)) for _ in range(n-2)])
    for _ in range(100):
        X=[gen() for j in range(n-4)]
        T=M([[*l,*x] for l,x in zip(L,zip(*X))])
        U=M(T.table()[:-2])
        if not U.det():continue
        E=U.inv()
        D=M([r+[0,0] for r in E.table()])
        if n==6:X.append([a+b for a,b in zip(*X)])
        if n==8:X.append([sum(r) for r in zip(*X)])
        roots=[]
        for c in X:
            top=[(a,y) for a,(_,y) in zip(c,L)]
            m=[mass(top,R,b) for b in ss]
            if not all(m):break
            z=[-s/t for s,t in zip(ss.values(),m)]
            if len(set(z))!=len(z):break
            roots.append(z)
        if len(roots)==len(X):return T,D,ss,X,roots
    raise ValueError('singular shift')

def poles(L,R,ctx,j):
    T,D,ss,X,roots=ctx
    n=len(L)
    c=X[j]
    for (b,s),z in zip(ss.items(),roots[j]):
        l=[(a+x*z,y) for (a,y),x in zip(L,c)]
        dual=D-M([[Q(0)],[Q(0)],*[[z*(int(h==j or j>=n-4))] for h in range(n-4)]])*M([D.table()[0]])
        if len(b)==2:
            i,h=b
            t=l[i][1]/l[h][1]
            assert l[i][0]==t*l[h][0]
            r=R.copy()
            r[h]=add(r[h],t,r[i])
            del l[i],r[i]
            P=M([[a+(t*x[i] if k==h else 0) for k,a in enumerate(x) if k!=i] for x in dual.table()])
            yield b,br(R[i],R[h])**2/t**2/s,(l,r,P),None
        else:
            B=tuple(k for k in range(n) if k not in b)
            a,y,u,v=[sum(l[k][m]*R[k][q] for k in b) for m,q in product(range(2),repeat=2)]
            assert a*v==y*u
            if u:w=(a/u,Q(1))
            elif v:w=(y/v,Q(1))
            else:raise ValueError('horizontal cut')
            def side(idxs,f):
                return [l[k] for k in idxs]+[w],[R[k] for k in idxs]+[(f*u,f*v)],M([[x[k] for k in idxs]+[0] for x in dual.table()])
            yield b,1/s,side(b,-1),side(B,1)

def join(A,B):
    # MHV times MHV. Lift indicator built by choosing the null side's first combination
    l,r,P=A
    x,y,Q1=B
    h,l0=l[-1]
    assert l0==1 and l[-1]==x[-1]
    v=P*M([[a-h*b] for a,b in l])
    return v.entries()[2:]

@cache
def inds(n,m):
    return list(cw(range(n),m))
@cache
def interpolation(d,m):
    h=inds(d,m)
    # use all nonnegative tuples with sum m
    vs=[[a.count(k) for k in range(d)] for a in h]
    mat=M([[prod(v[i] for i in a) for v in vs] for a in h])
    return M(vs).transpose(),mat.inv()

def accept(z,k,j,x):
    if k in z:assert z[k]==x,(k,j)
    z[k]=x

def sym(L,R,seed=404,ordinary=False):
    n=len(L)
    assert n in (6,7)
    d=n-4
    ctx=frame(L,R,seed)
    T,D=ctx[:2]
    vals={}
    for j in range(2 if n==7 else 3):
        targets=[a for a in inds(d,8) if (a.count(j)<(5 if n==7 else 4) if j<2 else a==(1,)*8)]
        data=[]
        for b,q,A,B in poles(L,R,ctx,j):
            if not B:
                l,r,P=A
                if n==6:
                    f=-f5(r,l)[0 if ordinary else 1]
                    # Hodge dual of R: component dual minors from P stacked with R^t
                    Z=P.table()+list(map(list,zip(*r)))
                    v=[M([Z[i] for i in (0,1,h,4,5)]).det() for h in (2,3)]
                    data.append((q*f,v))
                else:
                    U,y=sym(l,r,seed+1)
                    W,H=interpolation(2,8)
                    vals6=(H*M([[w] for w in y])).entries()
                    v=M((P*U).table()[2:])
                    y6=(M([u[2:] for u in v.table()])*W).transpose().table()
                    data.extend((q*w,x) for w,x in zip(vals6,y6))
            else:
                a,u=f4(*A[:2])
                h,k=(f4 if n==6 else f5)(*B[:2])
                data.append((q*(a*h if ordinary else (a*k+u*h)),join(A,B)))
        for t in targets:
            if j==2:
                # axis 0+1. Dual -0+1 annihilates the axis.
                x=sum(q*(w[1]-w[0])**8 for q,w in data)
                x-=sum(comb(8,a.count(0))*(-1)**a.count(0)*u for a,u in vals.items())
                accept(vals,(0,)*4+(1,)*4,j,x/70)
            else:accept(vals,t,j,sum(q*prod(w[k] for k in t) for q,w in data))
    return T,[vals[a] for a in inds(d,8)]

def hodge(P,Z,m):
    p=P.table()
    z=Z.transpose().table()
    return [M([p[0],p[1],*(p[k+2] for k in a),*z]).det() for a in combinations(range(len(p)-2),m)]

def shear(L,seed):
    h=next(i for i in range(seed,seed+10) if all(a*i+b for a,b in L))
    return [(a,b+h*a) for a,b in L]
