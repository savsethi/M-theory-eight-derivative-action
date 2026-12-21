"""Unit t8-normalized metric pair, Euler correction and product test.
Input is a sparse sum R_abcd = sum w A_ab B_cd in an orthonormal frame.
Pass covariant antisymmetric matrices. Signature can include a time axis.
"""
import sympy as s
from itertools import product, permutations,combinations
from functools import cache
from math import factorial
def contractions(terms,eta):
    g=s.diag(*eta)
    assert all(x in (-1,1) for x in eta)
    cov=tuple(s.ImmutableMatrix(A) for _,L,R in terms for A in (L,R))
    assert all(A.T==-A and A.rows==len(eta) for A in cov)
    end=[g*A for A in cov]
    @cache
    def pair(i,j):return end[i]*end[j]
    @cache
    def t8(I):
        i,j,k,l=I
        single=sum(s.trace(pair(i,a)*pair(b,c))
                   for a,b,c in [(j,k,l),(k,j,l),(k,l,j)])
        double=sum(s.trace(pair(i,a))*s.trace(pair(b,c))
                   for a,b,c in [(j,k,l),(k,j,l),(l,j,k)])
        return 8*single-2*double
    @cache
    def wedge(I):
        z={():1}
        for i in I:
            q={}
            for (a,b),v in cov[i].todok().items():
                if a>=b:continue
                for u,x in z.items():
                    if a in u or b in u:continue
                    m=tuple(sorted(u+(a,b)))
                    q[m]=q.get(m,0)+x*v*(-1)**sum((c>a)+(c>b) for c in u)
            z=q
        return z
    tt=ll=0
    for labels in product(range(len(terms)),repeat=4):
        w=s.prod(terms[j][0] for j in labels)
        L=tuple(sorted(2*j for j in labels));R=tuple(j+1 for j in L)
        tt+=w*t8(L)*t8(R)
        ll+=16*w*sum(s.prod(eta[i] for i in u)*x*wedge(R).get(u,0) for u,x in wedge(L).items())
    return tt,ll
def example(n,off,weights):
    assert sum(weights)==0
    for i,w in enumerate(weights):
        a=s.zeros(n)
        for b,c,v in [(0,i+1,1),((i+1)%3+1,(i+2)%3+1,-1)]:
            a[off+b,off+c]=v;a[off+c,off+b]=-v
        yield w,a,a
if __name__=='__main__':
    for l,r in [((1,2,-3),(3,-4,1)),((1,-1,0),(2,3,-5))]:
        x,y=[16*sum(a*a for a in z) for z in (l,r)]
        for dim,off in [(11,1),(10,1),(10,2)]:
            terms=list(example(dim,off,l))+list(example(dim,off+4,r))
            t,e=contractions(terms,[-1]+[1]*(dim-1))
            assert t==24*x*y and e==6*x*y
            print(dim,off,'t8t8',t,'L4',e,'tree',t-4*e,'local',t+4*e)
    assert s.Rational(-8*16*factorial(4)*24**2,73728)==-24
    print('K3 product, integrated metric term / beta = -24')
