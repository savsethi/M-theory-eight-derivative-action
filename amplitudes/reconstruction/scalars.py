"""Invariant multiplicities and the scalar geodesic of Appendix D."""
from collections import Counter
from itertools import combinations, permutations, product
from math import factorial
import sympy as s

def sign(p):
    return (-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])

def mul(a,b):
    out=Counter()
    for wt,c in a.items():
        for wu,d in b.items():
            out[tuple(x+y for x,y in zip(wt,wu))]+=c*d
    return out

def characters(m):
    w=list(product((-1,1),repeat=3))
    ext={k:Counter(tuple(map(sum,zip(*v))) if v else (0,0,0)
                   for v in combinations(w,k)) for k in range(9)}
    # dual Jacobi-Trudi: lambda=(m,m,m,m), transpose=(4,...,4)
    ch=Counter()
    for p in permutations(range(m)):
        a=Counter({(0,0,0):sign(p)})
        for i,j in enumerate(p):
            a=mul(a,ext.get(4-i+j,{}))
        ch.update(a)
    # multiply Weyl denominator prod_{positive roots}(1-e^-alpha)
    roots=[tuple(2*(i==j) for i in range(3)) for j in range(3)]
    for i,j in combinations(range(3),2):
        for sg in (+1,-1):
            roots.append(tuple(2*((k==i)+sg*(k==j)) for k in range(3)))
    wr=Counter({(0,0,0):1})
    for rt in roots:
        wr=mul(wr,{(0,0,0):1,tuple(-x for x in rt):-1})
    invariants=sum(c*ch[tuple(-x for x in wt)] for wt,c in wr.items())
    print("m, dim, invariant",m,sum(ch.values()),invariants)

def octonions():
    # Cayley-Dickson quaternion pair with (a,b)(c,d)=(ac-conj(d)b,da+b conj(c)).
    def qmul(i,j):
        if i==0 or j==0:return (max(i,j),1)
        if i==j:return (0,-1)
        for a,b,c in ((1,2,3),(2,3,1),(3,1,2)):
            if (a,b)==(i,j):return (c,1)
            if (b,a)==(i,j):return (c,-1)
        raise ValueError
    def oc(i,j):
        a,b=divmod(i,4); c,d=divmod(j,4)
        if (a,c)==(0,0):return qmul(b,d)
        if (a,c)==(0,1):
            k,t=qmul(d,b)
            return 4+k,t
        if (a,c)==(1,0):
            k,t=qmul(b,d)
            return 4+k,t*(-1 if d else 1)
        k,t=qmul(d,b)
        return k,t*(1 if d else -1)
    gs=[]
    for i in range(1,8):
        g=s.zeros(8)
        for j in range(8):
            k,h=oc(i,j);g[k,j]=h
        gs.append(g)
    for i,j in product(range(7),repeat=2):
        assert gs[i]*gs[j]+gs[j]*gs[i]==-2*int(i==j)*s.eye(8)
    return gs

pairs=list(combinations(range(8),2))
def blade(I):
    A=s.zeros(28)
    for i,p in enumerate(pairs):
        for j,q in enumerate(pairs):
            pq=p+q
            if len(set(pq))==4 and tuple(sorted(pq))==tuple(I):
                A[i,j]=sign(pq)
    return A


for degree in (3,4):characters(degree)
G=s.Matrix([[k[i,j] for k in octonions()] for i,j in pairs])
assert G.T*G==4*s.eye(7)
words=list(combinations(range(8),4))
def dual(I):
    J=tuple(i for i in range(8) if i not in I)
    return sign(I+J)*blade(J)
def cayley(I):
    return s.trace(G.T*(blade(I)-dual(I))*G)/12
Omega=s.Matrix([cayley(I) for I in words])
assert set(Omega)<=set([-1,0,1])
assert Omega.dot(Omega)==14
Ast=sum((cayley(I)*blade(I) for I in words),s.zeros(28))
assert Ast*G==3*G
print("Cayley support", [(I,o) for I,o in zip(words,Omega) if o])
t=s.symbols('t')

def check(X,name):
    A=sum((x*blade(I) for I,x in zip(words,X) if x),s.zeros(28))
    B=sum((x*dual(I) for I,x in zip(words,X) if x),s.zeros(28))
    assert A*B==B*A==s.zeros(28)
    D=-s.sqrt(2)*G.T*(A-B)*G/8
    O=X.dot(Omega); N=X.dot(X)
    # charpoly in a fresh variable to avoid rational function denominator
    y=s.symbols('y')
    det=s.Poly(D.charpoly(y).as_expr(),y).all_coeffs()
    determinant=s.expand(sum((-t)**i*c for i,c in enumerate(det)))
    expect=(1-O*t/s.sqrt(2)-(N-O**2)*t*t/8)**3
    assert s.expand(determinant-expect)==0
    F=(1-O*t/s.sqrt(2)-(N-O**2)*t*t/8)**(-1)
    print(name,"Omega,N,det",O,N,s.factor(determinant))
    print("derivatives", [s.simplify(s.diff(F,t,k).subs(t,0)) for k in range(1,5)])

def coords(items):
    return s.Matrix([items.get(I,0) for I in words])
a,b=s.symbols('a b')
check(coords({(0,1,2,3):a,(0,1,2,4):b}),"restricted")
check(coords({(0,1,2,3):2,(0,1,2,4):3,(0,1,2,5):4}),"fresh 3-term")
V=s.Matrix([[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[0,0,3,0],[2,0,0,0],[0,0,0,1],[0,-1,0,0]])
check(s.Matrix([V[list(I),:].det() for I in words]),"fresh 16-term")
