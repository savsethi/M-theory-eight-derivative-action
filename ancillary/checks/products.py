"""Extra predictions for a direct product of constant-curvature Einstein factors."""
from fr import *
from checks import explicit_metric,sparse,arrays
from math import factorial

def mixed(w,r,B,x):
    assert set(Counter(''.join(w)).values())=={2}
    v=x**((len(w)-r)//2)
    for I in components(w):
        u=[w[i] for i in I]
        j=sum(i<r for i in I)
        if (len(u)-j)%2:return 0
        v*=sum(contract(u,j,n)*k**j for n,k in (B if j==len(u) else B[:1]))
    return v

def metric_product(B):
    edges=[k for n,k in B for _ in range(comb(n,2))]
    t=24**2*sum(e**4 for e in edges)+6*8**2*sum(a*a*b*b for a,b in combinations(edges,2))
    t+=24*8**2*3*sum(comb(n,4)*k**4 for n,k in B)
    L=sum(factorial(4)*prod(Q(perm(n,2*j),factorial(j))*k**j for (n,k),j in zip(B,I))
        for I in product(*(range(n//2+1) for n,_ in B)) if sum(I)==4)
    return t,L

def evaluate(dims):
    B=[(4,Q(-4))]+[(n,Q(6,n-1)) for n in dims]
    x=-36
    assert sum(dims)==7 and all(k*(n-1)==(x/3 if i==0 else -x/6) for i,(n,k) in enumerate(B))
    tt,L=metric_product(B)
    _,G,sig,_=arrays(-4,1)
    offset=0
    R={}
    planes=[]
    for n,k in B:
        for a,b in combinations(range(offset,offset+n),2):
            w=k*sig[a]*sig[b]
            R[a,b,a,b]=R[b,a,b,a]=w
            R[b,a,a,b]=R[a,b,b,a]=-w
            planes.append(((a,b),w))
        offset+=n
    assert (tt,L)==explicit_metric(sig,planes)
    values=[(tt+4*L)/96]
    for r,table in rows.items():
        acc=0
        for w,q in table:
            v=mixed(w,r,B,x)
            if r>=2:assert v==sparse(w,[R]*r+[G]*(8-2*r),sig)
            else:assert v==term(w,r,-4,1,x)
            acc+=q*v
        values.append(acc)
    print('dims',dims,'tt',tt,'L4',L,'metric R3G2 R2G4 higher',*values[:3],sum(values[3:]),'total',sum(values))
if __name__=='__main__':
    for dims in [(7,),(2,5),(3,4),(2,2,3)]:evaluate(dims)
