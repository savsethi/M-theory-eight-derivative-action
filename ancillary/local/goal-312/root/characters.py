"""SO(11) Haar constant terms for the graded free-shell conservation quotient."""
from itertools import combinations
from functools import cache
from math import prod, factorial
from sympy import nextprime,isprime,primitive_root
from flint import nmod_mat
def count(p,N):
    assert isprime(p) and (p-1)%N==0 and isprime(N) and N>17
    z=pow(int(primitive_root(p)),(p-1)//N,p)
    out={}
    rho=(9,7,5,3,1)
    for I in combinations(range(1,N//2+1),5):
        def alt(l,k=1):
            return int(nmod_mat([[(pow(z,i*k*(a+2*b),p)-pow(z,-i*k*(a+2*b),p))%p for a,b in zip(rho,l)] for i in I],p).det())
        @cache
        def char(l,k=1):return alt(l,k)*pow(alt((0,)*5,k),-1,p)%p
        den=-alt((0,)*5)**2*pow(N,-5,p)%p
        @cache
        def power(a,r,m):
            # complete symmetric r-power at m extra derivatives
            if not r:return int(m==0)
            return sum(char((2+j,2,0,0,0) if a else (1+j,1,1,1,0),k)*power(a,r-k,m-j*k)
                for k in range(1,r+1) for j in range(m//k+1))*pow(r,-1,p)%p
        for n in range(5,9):
            for h in range(9-n):
                m=8-n-h
                for l in range(m+1):
                    v=sum(power(1,h,t)*power(0,n-h,m-l-t) for t in range(m-l+1))
                    key=n,h,l
                    out[key]=(out.get(key,0)+den*v*char((1,)*l+(0,)*(5-l)))%p
    return out
if __name__=='__main__':
    results=[]
    for N in (19,23,29):
        p=next(i for i in range(10**9//N*N+1,10**9+100000,N) if isprime(i))
        results.append(count(p,N))
        print(N,p)
    assert results[0]==results[1]==results[2]
    for n in range(5,9):
        for h in reversed(range(9-n)):
            v=[results[0][n,h,l] for l in range(9-n-h)]
            print(n,h,n-h,v,sum((-1)**i*j for i,j in enumerate(v)))
