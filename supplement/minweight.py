"""Independent invariant counts at minimum derivative weight: no derivative Koszul terms."""
from itertools import combinations
from math import comb, prod

# Distinct primes with an Nth root of unity, all N>8+9. No imported character code.
panels = [(19,1000199),(23,1000133),(29,1000037)]
classes = [(4,0),(3,2),(2,4),(1,6),(0,8)]

def root_of_order(N,p):
    for a in range(2,p):
        z = pow(a,(p-1)//N,p)
        if z != 1:
            assert pow(z,N,p)==1
            return z

def elementary(values, j, p):
    e = [1]+[0]*j
    for a in values:
        for k in range(j,0,-1):
            e[k]=(e[k]+a*e[k-1])%p
    return e[j]

def complete_from_adams(adams, n, p):
    h=[1]
    for r in range(1,n+1):
        h.append(sum(adams[k]*h[r-k] for k in range(1,r+1))*pow(r,-1,p)%p)
    return h

def weights(z,p):
    return [1]+z+[pow(x,-1,p) for x in z]

def Gchar(z,p):
    return elementary(weights(z,p),4,p)

def Rchar(z,p):
    # Riemann = Sym^2(Lambda^2 V)-Lambda^4 V. Weyl = Riemann-Sym^2 V.
    v=weights(z,p)
    A=elementary(v,2,p)
    A2=elementary([x*x%p for x in v],2,p)
    symA=(A*A+A2)*pow(2,-1,p)%p
    S=(sum(v)**2+sum(x*x for x in v))*pow(2,-1,p)%p
    return (symA-elementary(v,4,p)-S)%p

def measure(z,p):
    roots = list(z)
    for a,b in combinations(z,2):
        roots.extend([a*b%p,a*pow(b,-1,p)%p])
    out=1
    for a in roots:
        out=out*(1-a)*(1-pow(a,-1,p))%p
    return out

def count(N,p):
    root=root_of_order(N,p)
    total={key:0 for key in classes}
    for exponents in combinations(range(1,(N+1)//2),5):
        z=[pow(root,e,p) for e in exponents]
        g=[0]+[Gchar([pow(x,k,p) for x in z],p) for k in range(1,9)]
        r=[0]+[Rchar([pow(x,k,p) for x in z],p) for k in range(1,5)]
        F=complete_from_adams(g,8,p)
        H=complete_from_adams(r,4,p)
        M=measure(z,p)
        for h,f in classes:
            total[h,f]=(total[h,f]+M*H[h]*F[f])%p
    # Regular torus orbits have cardinality |W|, singular orbits zero measure.
    return {key:value*pow(pow(N,5,p),-1,p)%p for key,value in total.items()}

def crt(a,m,b,n):
    return a+m*((b-a)*pow(m,-1,n)%n)

assert Rchar([1]*5,1000199)==1144
assert Gchar([1]*5,1000199)==330
residues=[count(N,p) for N,p in panels]
for panel,r in zip(panels,residues):
    print(panel,r)
for h,f in classes:
    a=0; mod=1
    for r,(_,p) in zip(residues,panels):
        a=crt(a,mod,r[h,f],p); mod*=p
    bound=comb(1144+h-1,h)*comb(330+f-1,f)
    assert bound<mod and a<=bound
    print((h,f),'invariants',a,'dimension bound',bound)
