"""Ward projection on a superposition of eight three-forms (Section 5).
The calculation uses no couplings, stationary sums or fitted values.
"""
from residues import *
from itertools import permutations
from math import lcm
from flint import fmpz_mpoly_ctx
from collections import Counter, defaultdict
import external as st
import sympy as S

F=tuple(range(8))
T=tuple(range(4,11))
def sign(a):
    return (-1)**sum(i>j for i,j in combinations(a,2))
@cache
def state(t):
    if t[0]==-1:
        return st.add(st.H(t[1],t[1]),st.scale(st.H(t[2],t[2]),-1))
    return st.C(*t) if len(t)==3 else st.H(*t)

# Equivalent internal permutations modulo the stabilizer of Fano lines (upper bound for shape).
@cache
def rots():
    out={}
    for t in permutations(T):
        # For odd permutations reflect axis 4.
        p=tuple(range(4))+t
        key=tuple(len(state(tuple(p[i] for i in a))) for a in combinations(T,3))
        out.setdefault(key,p)
    assert len(out)==30
    return tuple(out.values())
@cache
def integer(t):
    a=state(t)
    c=next(iter(a.values()))
    z={k:Q(str(S.cancel(v/c))) for k,v in a.items()}
    m=lcm(*(int(x.q) for x in z.values()))
    return {k:int(v*m) for k,v in z.items()},c/m
def normalize(w,alt=False):
    def turn(p):
        return tuple(tuple(p[i] if i>0 else i for i in a) for a in w)
    candidates=[(turn(p), sign(p)**sum(k.count(p.index(4)) for k in w if k[0]!=-1)) for p in rots()]
    candidates.sort(key=lambda a:prod(len(state(t)) for t in a[0]))
    t,rotation=candidates[int(alt)]
    X,C=zip(*(integer(b) for b in t))
    forms=sum(len(b)==3 and b[0]!=-1 for b in w)
    div=S.I if forms%2 else S.S.One
    return X,Q(str(S.cancel(rotation*prod(C)*(S.sqrt(2) if len(w)==7 else 1)/div)))
def occ(W,lo=2,hi=6):
    def emit(j,slots,acc,par):
        if j==len(W):
            yield tuple(slots),acc
            return
        for u,v in W[j].items():
            b=list(slots)
            for i in u:b[i]|=1<<j
            if any((k.bit_count()>hi or k.bit_count()+len(W)-j-1<lo) for k in b):continue
            yield from emit(j+1,b,acc*v*(-1)**sum((par>>(i+1)).bit_count() for i in u),par^sum(1<<i for i in u))
    return emit(0,[0]*8,1,0)

W=list(combinations(F,4))
def hessian():
    # Real symmetric oriented tensor in the scalar word basis
    h=defaultdict(int)
    def add(k,u):
        for i,j in product(u,repeat=2):
            h[i,j]+=k*u[i]*u[j]
    add(S.Rational(4,9),st.add(*(st.H(i,i) for i in T)))
    for i in T:add(2,st.C(2,3,i))
    for a in combinations(T,3):add(-1,st.C(*a))
    for a in W:
        b=tuple(i for i in F if i not in a)
        h[a,b]-=S.Rational(3,5)*sign(a+b)
    return {k:Q(str(x)) for k,x in h.items() if x}
def match(q):
    if not q:yield ()
    else:
        for j in range(1,len(q),2):
            for a,b in product(match(q[1:j]),match(q[j+1:])):
                yield ((q[0],q[j]),)+a+b

@cache
def support():
    H=hessian()
    tab={}
    for (a,b),v in H.items():
        t=tuple(2+(j in a)+(j in b) for j in range(8))
        tab.setdefault(t,{})[a]=v*sign(a+b)
    ans={}
    for t,row in tab.items():
        singles=tuple(j for j,i in enumerate(t) if i==3)
        dup=tuple(j for j,i in enumerate(t) if i==4)
        mm=list(match(singles))
        keys=[tuple(sorted(a+dup)) for a in combinations(singles,len(singles)//2)]
        A=M([[prod((int(i in a)-int(j in a)) for i,j in m) for m in mm] for a in keys])
        y=M([[row.get(a,0)] for a in keys])
        B=A.transpose()
        c=(B*A).solve(B*y)
        assert A*c==y
        ans[t]=[(z,m) for z,m in zip(c.entries(),mm) if z]
    return ans

def waves():
    # A 2 in this list denotes a null polarization in the momentum plane.
    L = [(Q(1),Q(j)) for j in F]
    R = [tuple(map(Q,w)) for w in [(-4,3),(-2,1),(2,1),(2,-2),
                                     (-1,-1),(-1,-4),(27,-13),(-23,15)]]
    check(L,R)
    words = [(4,5,6),(7,8,9),(4,7,10),(5,8,10),(6,9,10),(4,5,7),(4,6,8),(5,9,10)]
    turn = [6,7,7,10,9,4,8,9]
    terms = {}
    for m in range(256):
        parts = tuple(tuple(2 if m>>i&1 and k==turn[i] else k for k in w)
                      for i,w in enumerate(words))
        if all(sum(k in w for w in parts)%2==0 for k in T):
            terms[m]=parts
    assert list(terms)==[83,85,195,197]
    return L,R,terms

def mhv6(l,r,seed):
    ctx=frame(l,r,seed)
    f=h=Q(0)
    for I,q,A,B in poles(l,r,ctx,0):
        if B:continue
        a,b=f5(*A[:2])
        f+=q*a;h+=q*b
    return f,h
def biv(E):
    return M([[E[i,k]*E[j,l]-E[i,l]*E[j,k] for k,l in combinations(range(E.ncols()),2)] for i,j in combinations(range(E.nrows()),2)])
def sing(L,R,seed,axis):
    ctx=frame(L,R,seed)
    entries=[];H=[]
    for I,q,A,B in poles(L,R,ctx,axis):
        if not B:
            l,r,P=A
            # Degree 24 on the true merged spinors, including all moving lower states
            U,f=sym(l,r,seed+31)
            E=M([(P*U).table()[k][2:] for k in range(2,6)])
            W,V=interpolation(3,8)
            p=(V*M([[x] for x in f])).entries()
            entries.extend((q*a,w) for a,w in zip(p,(E*W).transpose().table()))
            # Reflected branch absent here. The Hessian reaches six via two angle cuts.
            inner=frame(l,r,seed+31)
            assert inner[0]==U
            E2=biv(E)
            for J,b,C,D in poles(l,r,inner,0):
                if D:continue
                m=hodge(C[2],M(C[1]),2)
                y=(E2*M([[x] for x in m])).entries()
                H.append((q*b,y))
        else:
            a,b=(f4 if len(I)==3 else f5)(*A[:2])
            c,d=mhv6(*B[:2],seed+94) if len(I)==3 else f5(*B[:2])
            entries.append((q*(a*d+b*c),join(A,B)))
    assert len(entries)==28*45+56+35 and len(H)==28*21
    return ctx[0],entries,H
def table(l,r,seed):
    mat=[];h=None;known={}
    for axis in [0,1]:
        T,entries,H=sing(l,r,seed,axis)
        print('axis',axis,len(entries),len(H),flush=True)
        # Multilinear rather than divided-power coefficients
        new=[k for k in inds(4,8) if k.count(axis)<6]
        for k in new:
            v=sum(a*prod(x[i] for i in k) for a,x in entries)
            if k in known:assert known[k]==v
            known[k]=v
        print('singlet',len(known),flush=True)
        A=[sum(a*prod(x[i] for i in k) for a,x in H) for k in inds(6,4)]
        if h is not None:assert h==A
        h=A
    assert len(known)==165
    return T.table(),[known[t] for t in inds(4,8)],h
def support24():
    z=support()
    d=lcm(*(int(c.q) for a in z.values() for c,_ in a))
    return {k:[(int(c*d),m) for c,m in a] for k,a in z.items()},d
def project(T,s,h):
    ctx=fmpz_mpoly_ctx.get(tuple('abcdef'))
    zero=ctx.constant(0)
    X=ctx.gens()
    scale=lcm(*(int(x.q) for row in T for x in row))
    P=list(combinations(range(4),2))
    @cache
    def dets(t):
        k=t.bit_count()-2
        z=[]
        for I in combinations(range(4),k):
            a=M([[T[i][j] for j in [0,1,*(u+2 for u in I)]] for i in F if t>>i&1]).det()*scale**k
            assert a.q==1
            z.append(int(a))
        return z
    @cache
    def linear(t):
        return sum(k*b for k,b in zip(X,dets(t)))
    @cache
    def pair(u,v):
        a,b=dets(u),dets(v)
        return sum((a[i]*b[j]-a[j]*b[i])*x for (i,j),x in zip(P,X))
    sig,D=support24()
    def apply(poly,raw,n,k):
        q={tuple(t.count(j) for j in range(6)):a for t,a in zip(inds(n,k),raw)}
        return sum((q[a]*int(v) for a,v in poly.to_dict().items()),Q(0))/scale**8
    def evaluate(w,alt):
        X,c=normalize(w,alt)
        a=zero;b=zero
        for o,k in occ(X,2,4):
            heights=tuple(t.bit_count() for t in o)
            if heights==(3,)*8:a+=k*prod(linear(t) for t in o)
            if heights not in sig:continue
            fac=k*prod(dets(t)[0] for t in o if t.bit_count()==2)
            col=prod(linear(t) for t in o if t.bit_count()==4)
            b+=fac*col*sum((z*prod(pair(o[i],o[j]) for i,j in pairs) for z,pairs in sig[heights]),zero)
        # detector spin(l,r) is twice canonical p. Each mixed screen is -sqrt2 U.
        return c*2**10*apply(a,s,4,8)/4,c*2**10*apply(b,h,6,4)/(2*D)
    return evaluate

def calculate():
    L,R,terms=waves()
    evaluate=project(*table(shear(L,151),shear(R,293),13639))
    for mask,w in terms.items():
        y=evaluate(w,False)
        assert y==evaluate(w,True)
        yield mask,y

if __name__=='__main__':
    total=Q(0)
    for mask,(a,b) in calculate():
        print(mask,a,b,a+b)
        total+=a+b
    print('sum',total)
