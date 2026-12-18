"""Polynomial and independent exact checks for four two-planes and one three-space."""
from products import metric_product,explicit_metric
import sympy as S
from itertools import combinations
x,y,z=S.symbols('x y z')
A=x+y+z
K=[-12*A,6*A-18*x,6*A-18*y,6*A-18*z,3*A]
B=list(zip((2,2,2,2,3),K))
tt,L=metric_product(B)
t=S.expand(tt)
l=S.expand(L)
p=S.expand((t+4*l)/96)
print('tt',t)
print('L4',l)
print('metric',p)
print('symmetric',S.symmetrize(p,[x,y,z],formal=True))
print('in A, xy+yz+zx, xyz',S.factor(S.symmetrize(p,[x,y,z],formal=True)[0]))
sig=[-1]+[1]*10
points=[]
for i in range(5):
    for j in range(5-i):
        val={x:i,y:j,z:1}
        off=0
        planes=[]
        for n,k in B:
            for a,b in combinations(range(off,off+n),2):
                planes.append(((a,b),int(k.subs(val))*sig[a]*sig[b]))
            off+=n
        assert explicit_metric(sig,planes)==(t.subs(val),l.subs(val))
        points.append((i,j,1))
print('matched all 15 triangular interpolation nodes at z=1')
for u in [(1,0,0),(1,1,0),(1,1,1),(1,-1,0),(1,2,3)]:
    print(u,*(expr.subs(dict(zip([x,y,z],u))) for expr in (t,l,p)))
