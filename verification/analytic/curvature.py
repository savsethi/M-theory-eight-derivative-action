"""Weyl singlet upper bound, physical separation and a constant top evaluation."""
from itertools import permutations, product, combinations
from math import prod
from random import Random
import sympy as S

p4=list(permutations(range(4)))
def sign(t):
    return (-1)**sum(x>y for x,y in combinations(t,2))

# Each factor has three signed pair choices, with sum zero.
def edges(abc):
    a,b,c=abc
    return [(i,j) for (i,j),m in zip(combinations(range(4),2),(a,b,c,c,b,a)) for _ in range(m)]
def orders(e):
    return [tuple(i for i,pair in enumerate(e) if j in pair) for j in range(4)]
def generators(e):
    for i in range(1,8):
        if e[i]==e[i-1]:
            t=list(range(8));t[i-1],t[i]=i,i-1
            yield t
    for p in p4:
        y=[tuple(sorted((p[i],p[j]))) for i,j in e]
        if sorted(y)==e:
            yield sorted(range(8),key=lambda j:(y[j],j)) # inverse also acts
def quotient(abc):
    e=edges(abc);v=orders(e)
    cols=list(product(range(3),repeat=4))
    rel=set()
    for u in cols:
        for i in range(4):
            if u[i]==2:
                rel.add(tuple(1 if x[:i]+x[i+1:]==u[:i]+u[i+1:] else 0 for x in cols))
    for g in generators(e):
        image=[[g[x] for x in t] for t in v]
        perm=[]
        for t in image:perm.append(next(i for i in range(4) if i not in perm and v[i]==tuple(sorted(t))))
        sig=prod(map(sign,image))
        for u in cols:
            new=[None]*4
            for i,t in enumerate(image):
                q=[t.index(min(t)),0]
                pairs=[(0,1+u[i])]+[tuple(j for j in range(1,4) if j!=1+u[i])]
                pair=next(b for b in pairs if q[0] in b)
                partner=t[sum(pair)-q[0]]
                new[perm[i]]=sorted(t).index(partner)-1
            r=[0]*81
            r[cols.index(u)]+=1;r[cols.index(tuple(new))]-=sig
            rel.add(tuple(r))
    piv=S.polys.matrices.DomainMatrix.from_Matrix(S.Matrix(sorted(rel))).rref()[1]
    out=[]
    for j,u in enumerate(cols):
        if j in piv:continue
        slots=[]
        for t,k in zip(v,u):
            slots.append((t[0],t[1+k])+tuple(t[i] for i in range(1,4) if i!=1+k))
        out.append(slots)
    print('edges',abc,'quotient',len(out))
    return out

def dot(p,q):
    return sum(x*y*(-1 if i in (0,3,4,5) else 1) for i,(x,y) in enumerate(zip(p,q)))
def fixture(seed):
    # Extra negative directions continue to i times real spatial axes.
    r=Random(seed)
    m,n=seed+2,1
    e,x,y=m*m+n*n,m*m-n*n,2*m*n
    vectors=[]
    for t,a,b in ((e,e,0),(e,-e,0),(-e,x,y),(-e,-x,-y)):
        p=(t,a,b)+(0,)*8
        u=[r.randrange(-3,4) for _ in range(6)]
        w=[r.randrange(-3,4) for _ in range(2)]
        def sphere(z):
            d=sum(i*i for i in z)
            return [1-d]+[2*i for i in z],1+d
        h,f=sphere(w)
        # screen: (-b,a)/e, 5 positive axes, 3 negative
        z,d=sphere(u[:5])
        v=(0,-b*z[0]*f,a*z[0]*f,*(i*e*d for i in h),*(i*e*f for i in z[1:]))
        assert len(v)==11 and dot(p,p)==dot(p,v)==dot(v,v)==0
        vectors.extend((p,v))
    assert not any(map(sum,zip(*vectors[::2])))
    assert all(dot(i,j) for i,j in combinations(vectors[::2],2))
    return [[dot(i,j) for j in vectors] for i in vectors]
def value(slots,gram):
    # Edge (-) sign per flip of p wedge v. R=(p wedge v)^2/2.
    z=0
    for legs in p4:
        maps=[[] for i in range(8)]
        for i,t in enumerate(slots):
            for j,k in enumerate(t):
                maps[k].append((2*legs[i],2*i+j//2,j%2))
        tab=[(a,c,[[gram[x+(b^s)][y+(d^t)] for t in (0,1)] for s in (0,1)])
             for (x,a,b),(y,c,d) in maps]
        for bits in product((0,1),repeat=8):
            z+=(-1)**sum(bits)*prod(M[bits[a]][bits[c]] for a,c,M in tab)
    return S.Rational(z,16)

def rank():
    cols=sum((quotient(a) for a in [(4,0,0),(3,1,0),(2,2,0),(2,1,1)]),[])
    assert len(cols)==7
    mat=S.Matrix([[value(col,fixture(seed)) for col in cols] for seed in range(1,7)])
    pivot=mat.rref()[1]
    det = mat[:,list(pivot)].det()
    print('wave rank',len(pivot),'columns',pivot,'minor mod 1000033',det % 1000033)
    assert len(pivot)==6 and det % 1000033 == 808606

# External directions are (0,9,10), and the two four-manifolds use
# (1,...,4) and (5,...,8). This even permutation preserves orientation.
def top():
    I=S.I
    X=S.Matrix([[0,1],[1,0]]);Y=S.Matrix([[0,-I],[I,0]]);Z=S.diag(1,-1)
    def mul(t):return S.kronecker_product(*t).as_immutable()
    g=[I*mul([Z]*5)]+[mul([Z]*j+[a]+[S.eye(2)]*(4-j)) for j in range(5) for a in (X,Y)]
    assert prod(g,start=S.eye(32))==-S.eye(32)
    C=prod(g[2::2],start=S.eye(32))
    assert C.T==-C and all((C*a).T==C*a for a in g)
    s=S.eye(32)[:,0]+S.eye(32)[:,31]
    def bil(A):return (s.T*C*A*s)[0]
    q=[bil(a) for a in g]
    m={(a,b):bil(g[a]*g[b]) for a,b in combinations(range(11),2)}
    assert q[0] and not any(q[1:]) and m[9,10]==q[0]
    R={}
    for t in (1,5):
        for j,w in [(1,[(0,1,1),(2,3,-1)]),(-1,[(0,2,1),(1,3,1)])]:
            A={(a+t,b+t):v for a,b,v in w}
            A.update({(b,a):-v for (a,b),v in A.items()})
            assert sum((v*g[a]*g[b]*s for (a,b),v in A.items()),S.zeros(32,1))==S.zeros(32,1)
            for u,v in product(A,repeat=2):R[u+v]=j*A[u]*A[v]
    r=lambda *x:R.get(x,0)
    assert all(r(a,b,c,d)+r(a,c,d,b)+r(a,d,b,c)==0 for a,b,c,d in product(range(1,9),repeat=4))
    assert all(sum(r(a,b,a,d) for a in range(1,9))==0 for b,d in product(range(1,9),repeat=2))
    def tr2(t):
        return sum(sign(p)*r(a,b,*p[:2])*r(b,a,*p[2:]) for p in permutations(range(t,t+4))
                   for a,b in product(range(t,t+4),repeat=2))//4
    Q=-S.Rational(tr2(1)*tr2(5),2)
    K=-m[9,10]*Q/q[0]
    print('q',q,'m9,10',m[9,10],'trR2',tr2(1),tr2(5),'Q',Q,'K/cX',K)
    assert K==128
    return R,K


# Compare the Einstein amplitude and t8 t8 R^4/96 on these same six waves.
# In this section a vector denotes a lower-index column.
eta=S.diag(-1,1,1,-1,-1,-1,1,1,1,1,1)
def legs(seed):
    r=Random(seed)
    m=seed+2
    e,x,y=m*m+1,m*m-1,2*m
    def sph(v):
        d=sum(i*i for i in v)
        return [1-d]+[2*i for i in v],1+d
    out=[]
    for t,a,b in ((e,e,0),(e,-e,0),(-e,x,y),(-e,-x,-y)):
        u=[r.randrange(-3,4) for _ in range(6)]
        z,d=sph(u[:5]);h,f=sph([r.randrange(-3,4) for _ in range(2)])
        out.extend([S.Matrix([t,a,b]+[0]*8),S.Matrix([0,-b*z[0]*f,a*z[0]*f]+[i*e*d for i in h]+[i*e*f for i in z[1:]])])
    M=S.Matrix.hstack(*out)
    assert M.T*eta*M==S.Matrix(fixture(seed))
    return out[::2],out[1::2]
def square(k):return k.dot(eta*k)
def masks(m):return (i for i in range(1,m+1) if (i&m)==i)
def einstein(n):
    p,v=legs(n)
    K={m:sum((p[i] for i in range(3) if m>>i&1),S.zeros(11,1)) for m in range(8)}
    H={1<<i:v[i]*v[i].T for i in range(3)}
    B={0:eta};Gamma={}
    # Gamma[m][a] is the mixed matrix Gamma^i_{a j}/i.
    def ric(m):
        B[m]=-sum((eta*H[i]*B[m^i] for i in masks(m)),S.zeros(11))
        g=[]
        for a in range(11):
            Z=S.zeros(11)
            for i in masks(m):
                k,h=K[i],H[i]
                Z+=B[m^i]*(k[a]*h+h[:,a]*k.T-k*h[a,:])/2
            g.append(Z)
        Gamma[m]=g
        row=K[m].T
        A=S.Matrix.vstack(*(row*U for U in g))
        T=S.Matrix([U.trace() for U in g])
        Y=-A+T*row
        for j in masks(m):
            if j==m:continue
            U,V=Gamma[j],Gamma[m^j]
            tr=S.Matrix([[x.trace() for x in U]])
            Y-=S.Matrix.vstack(*(tr*x for x in V))
            Y+=S.Matrix(11,11,lambda a,b:sum(U[a][i,h]*V[b][h,i] for i in range(11) for h in range(11)))
        assert Y==Y.T
        return Y
    for i in range(1,8):
        H.setdefault(i,S.zeros(11))
        z=ric(i)
        if i.bit_count()==1:assert z.is_zero_matrix
        elif i!=7:
            H[i]=-2*z/square(K[i])
            assert ric(i).is_zero_matrix
    b=eta*v[3]
    amp=-b.dot(z*b)
    s,t,u=[-square(p[0]+p[i]) for i in (1,2,3)]
    A,B1,C,D=[eta*(k*w.T-w*k.T) for k,w in zip(p,v)]
    T=8*(A*B1*C*D+A*C*B1*D+A*C*D*B1).trace()-2*sum((A*U).trace()*(V*W).trace() for U,V,W in [(B1,C,D),(C,B1,D),(D,B1,C)])
    print(n,'Einstein',amp,'t8',T,'residual',2*s*t*u*amp-T**2/64)
    assert 2*s*t*u*amp==T**2/64

if __name__ == '__main__':
    top()
    rank()
    for seed in range(1, 7):
        einstein(seed)
