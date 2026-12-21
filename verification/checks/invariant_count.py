"""Exact O(d) algebraic invariant dimensions for Sym^n(Lambda^4 V).

Schur-Weyl duality and orthogonal branching: each GL(d) Schur module
S_lambda V contains one O(d) invariant iff all parts of lambda are even
(and len(lambda) <= d). Compute Schur multiplicity of h_n[e_4] by the
power-sum character inner product using Murnaghan-Nakayama beta sets.
"""
from functools import lru_cache
from fractions import Fraction
from collections import defaultdict, Counter
from math import factorial

def partitions(n, cap=None):
    if n == 0:
        yield ()
        return
    for a in range(min(n, cap or n), 1-1, -1):
        for rest in partitions(n-a, a):
            yield (a,) + rest

def z(mu):
    p = 1
    for k,v in Counter(mu).items():
        p *= k**v * factorial(v)
    return p

def plethysm(n, base, exterior=False):
    h=[{():Fraction(1)}]
    e4 = base
    for j in range(1,n+1):
        row=defaultdict(Fraction)
        for k in range(1,j+1):
            for mu, c in e4.items():
                kmu=tuple(k*x for x in mu)
                for nu,b in h[j-k].items():
                    row[tuple(sorted(kmu+nu,reverse=True))]+=((-1)**(k-1) if exterior else 1)*c*b/j
        h.append({mu:c for mu,c in row.items() if c})
    return h[-1]

@lru_cache(maxsize=500000)
def chi(beta, mu):
    if not mu:
        return 1
    k=mu[0]
    total=0
    for i,b in enumerate(beta):
        c=b-k
        if c<0 or c in beta:
            continue
        j=i
        while j+1<len(beta) and beta[j+1]>c:
            j+=1
        new=beta[:i]+beta[i+1:j+1]+(c,)+beta[j+1:]
        total += (-1)**(j-i)*chi(new,mu[1:])
    return total

def dim(h, total_degree):
    mult_by_len=defaultdict(int)
    for p in partitions(total_degree//2):
        lam=tuple(2*k for k in p)
        beta=tuple(k+len(lam)-i-1 for i,k in enumerate(lam))
        m=sum(c*chi(beta,mu) for mu,c in h.items())
        assert m.denominator==1 and m>=0
        mult_by_len[len(lam)] += m.numerator
    return dict(sorted(mult_by_len.items()))

def multiply(f,g):
    row=defaultdict(Fraction)
    for mu,c in f.items():
        for nu,b in g.items():
            row[tuple(sorted(mu+nu,reverse=True))]+=c*b
    return {mu:c for mu,c in row.items() if c}

if __name__ == '__main__':
    e4 = {mu:Fraction((-1)**(4-len(mu)),z(mu)) for mu in partitions(4)}
    s22 = {(1,1,1,1):Fraction(1,12), (2,2):Fraction(1,4), (3,1):Fraction(-1,3)}
    for n in [2,4,6,8]:
        m=dim(plethysm(n,e4),4*n)
        print('G^'+str(n),'length distribution',m,'dim11',sum(v for k,v in m.items() if k<=11),'stable',sum(m.values()),flush=True)
        chi.cache_clear()
    for r,g in [(1,6),(2,4),(3,2),(4,0)]:
        m=dim(multiply(plethysm(r,s22),plethysm(g,e4)),4*(r+g))
        print('R^'+str(r)+'G^'+str(g),'length distribution',m,'dim11',sum(v for k,v in m.items() if k<=11),'stable',sum(m.values()),flush=True)
        chi.cache_clear()

    s2 = {(2,):Fraction(1,2),(1,1):Fraction(1,2)}
    for r,g in [(1,6),(2,4),(3,2),(4,0)]:
        # As an O(d) module, algebraic curvature = Weyl + Sym^2(V).
        # Sym_t(Weyl) = Sym_t(curvature) * Lambda_{-t}(Sym^2(V)).
        row=defaultdict(Fraction)
        for j in range(r+1):
            for mu,c in multiply(multiply(plethysm(r-j,s22),plethysm(j,s2,exterior=True)),plethysm(g,e4)).items():
                row[mu] += (-1)**j*c
        # The virtual summands have different GL degrees; split by total degree.
        by_degree=defaultdict(dict)
        for mu,c in row.items():
            if c: by_degree[sum(mu)][mu]=c
        # Schur coefficients may be negative for virtual pieces.
        count=0
        for degree,h in by_degree.items():
            for p in partitions(degree//2):
                if len(p)>11:
                    continue
                lam=tuple(2*k for k in p)
                beta=tuple(k+len(lam)-i-1 for i,k in enumerate(lam))
                m=sum(c*chi(beta,mu) for mu,c in h.items())
                assert m.denominator==1
                count+=m.numerator
        print('W^'+str(r)+'G^'+str(g),'dim11',count,flush=True)
        chi.cache_clear()
