"""S8/b4 scalar of the fitted RRR GG contact on arbitrary frame jets.
The caller supplies the metric signature, all R_abcd entries, and G in ascending slots.
No use of linear equations, pair symmetrization or unlabeled factorials.
"""
from candidate import words,coef
from itertools import permutations,combinations
from collections import defaultdict,Counter
from math import prod
def expand(F):
    return {w:x*(-1)**sum(i>j for i,j in combinations(w,2)) for u,x in F.items() for w in permutations(u)}
def contract(t,T,sig):
    # Eliminate the pair with most shared indices.
    factors=list(zip(t,T))
    while len(factors)>1:
        def score(p):
            (a,A),(b,B)=(factors[i] for i in p)
            return (len(set(a)&set(b)),-len(A)*len(B))
        i,j=max(combinations(range(len(factors)),2),key=score)
        b,B=factors.pop(j);a,A=factors.pop(i)
        shared=[c for c in a if c in b]
        ia=[a.index(c) for c in shared];ib=[b.index(c) for c in shared]
        ka=[i for i,c in enumerate(a) if c not in shared]
        kb=[i for i,c in enumerate(b) if c not in shared]
        table=defaultdict(list)
        for u,x in A.items():
            s=tuple(u[i] for i in ia)
            table[s].append((tuple(u[i] for i in ka),x*prod(sig[i] for i in s)))
        z=Counter()
        for u,y in B.items():
            s=tuple(u[i] for i in ib)
            for v,x in table.get(s,()):
                z[v+tuple(u[i] for i in kb)]+=x*y
        factors.append((''.join(c for c in a+b if c not in shared),{k:x for k,x in z.items() if x}))
    return factors[0][1].get((),0)
lorentz=(-1,)+(1,)*10
def scalar(R,F,sig=lorentz):
    G=expand(F)
    return sum(c*contract(t,(R,R,R,G,G),sig) for t,c in zip(words,coef) if c)
def polarized(t,R,G,sig=lorentz):
    # G already expanded. No Fourier factors inserted.
    return sum(contract(t,r+f,sig) for r in permutations(R) for f in permutations(G))
if __name__=='__main__':
    from five import vec,wedge,curvature
    p=[vec(u) for u in ((3,3,0,0),(4,0,4,0),(5,-3,-4,0),(-6,0,0,-6),(-6,0,0,6))]
    R=[curvature(a,{(i,j):1,(j,i):1}) for a,(i,j) in zip(p,[(4,5),(5,6),(6,4)])]
    F=[expand(wedge(a,u)) for a,u in zip(p[3:],[{(4,7,8):1},{(4,7,8):1,(5,7,9):2}])]
    z=polarized(('abcd','cdef','efab','ghij','ghij'),R,F)
    assert z==214990848
    print('267 stripped i from G',z)
    y=[-polarized(t,R,F) for t in words]
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    from lift import internal,columns,Q
    gram={(i,j):sum(lorentz[a]*x*p[j].get((a,),0) for (a,),x in p[i].items())
          for i in range(5) for j in range(i+1,5)}
    def compare(F1):
        return [-sum(c*prod(gram[t] for t in w) for w,c in poly.items())/Q(8)
                for poly in columns(internal(((4,5),(5,6),(4,6),(4,7,8),F1)))]
    assert y==[x+2*z for x,z in zip(compare((4,7,8)),compare((5,7,9)))]
    print('267 full fit, all 30 columns agree',sum(a*b for a,b in zip(y,coef)))

