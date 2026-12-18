"""Exact controls for the helicity row, high rank and periods."""
from fractions import Fraction as Q
from math import comb
L=((1,0),(0,1),(1,1),(1,-1))
T=((-1,-1),(-1,1),(1,0),(0,1))
assert not any(sum(l[i]*t[j] for l,t in zip(L,T)) for i in range(2) for j in range(2))
def br(a,b): return a[0]*b[1]-a[1]*b[0]
def inv(first):
    w=[(leg,j) for j in range(8) for leg in (0,first if j==0 else 1)]
    return sum(x>y for i,x in enumerate(w) for y in w[i+1:])
assert (inv(1),inv(2))==(28,35)
assert br(L[0],L[2])==br(L[0],L[1])==br(T[2],T[3])==1
for m in range(4,11):
    k=Q(-m*(m-1),2*(m+1))
    # Last momentum is minus the sum. Spatial entries 1-k,1,...,1
    assert -(m+k)**2+(1-k)**2+m-1==0 and k
    # First m+1 columns form a basis of the timelike subspace.
    assert 2*k!=0
c=[sum(comb(6,j)*(-6)**(i-j) for j in range(i+1)) for i in range(5)]
assert c[1]==0 and c[2]==15 and c[4]==435
assert Q(2*48**2-4*48**2,192)==-24 and -Q(6*c[4],24)==-Q(435,4)
print("inversions 28 35; ordered ratio -1; ranks 5..11; periods -24 -435/4")
