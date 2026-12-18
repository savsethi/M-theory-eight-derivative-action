from itertools import combinations, permutations, product
from functools import cache
from collections import Counter
def allgraphs(degrees,forbid=lambda i,j:False):
    d=list(degrees)
    def rec(i,j):
        if i==len(d):yield (); return
        if not d[i]:yield from rec(i+1,i+2);return
        if d[i]>sum(d[j:]):return
        for k in range(j,len(d)):
            if d[k] and not forbid(i,k):
                d[i]-=1; d[k]-=1
                for r in rec(i,k):yield ((i,k),)+r
                d[k]+=1; d[i]+=1
    yield from rec(0,1)
def images(g,h):
    return tuple(sorted(tuple(sorted((h[i],h[j]))) for i,j in g))
def group(k):
    for a,b,c in product(permutations(range(3)),permutations((3,4)),product(range(k),repeat=3)):
        yield tuple(k*a[i]+(j+c[i])%k for i in range(3) for j in range(k))+tuple(i+3*(k-1) for i in b)
def words(E,k):
    w=['']*(3*k+2)
    for a,(i,j) in enumerate(E):
        w[i]+=chr(97+a);w[j]+=chr(97+a)
    return tuple(''.join(w[i*k:(i+1)*k]) for i in range(3))+tuple(w[-2:])
def orbits(k,d):
    seen=set()
    for E in allgraphs((2,)*(k*3)+(d,d),lambda i,j:j<k*3 and i//k==j//k):
        if E in seen:continue
        seen.update(images(E,h) for h in group(k))
        yield E
def samples():
    for e in orbits(1,3):yield tuple(tuple(ord(c)-93 for c in w) for w in words(e,1))
if __name__=='__main__':
    print(list(samples()))
    print(len(list(orbits(2,4))))


from flint import fmpq_mat
def sign(t):return (-1)**sum(a>b for a,b in combinations(t,2))
@cache
def orbit_map():
    db={}
    names=[];bad=set()
    for i,E in enumerate(orbits(2,4)):
        names.append(words(E,2))
        for h in group(2):
            # Transport each old edge label along h. Sort edges to canonical
            # order, then compare each vertex orientation.
            edges=[tuple(sorted((h[u],h[v]))) for u,v in E]
            order=sorted(range(10),key=edges.__getitem__)
            seq=[order.index(j) for u in range(8) for j,e in enumerate(E) if u in e]
            s=1
            for u in (0,2,4,6,8,10,12,16):s*=sign(seq[u:u+(2 if u<12 else 4)])
            e=tuple(sorted(edges))
            if e in db and db[e]!=(i,s):bad.add(i)
            db[e]=(i,s)
    return names,db,bad
def lookup(w):
    names,db,bad=orbit_map()
    parts=sum(([x[:2],x[2:]] for x in w[:3]),[])+list(w[3:])
    labs=sorted(set(''.join(parts)))
    edges=[tuple(i for i,a in enumerate(parts) if c in a) for c in labs]
    seq=sorted(range(len(labs)),key=edges.__getitem__)
    s=1
    for a in parts:s*=sign([seq.index(labs.index(c)) for c in a])
    k,t=db[tuple(sorted(edges))]
    return k,s*t
def reduce_basis():
    names,db,bad=orbit_map()
    equations=[]
    for i,w in enumerate(names):
        k,t=lookup(w)
        assert k==i and (t==1 or k in bad)
        if i in bad:equations.append([int(j==i) for j in range(len(names))])
        for j in range(3):
            a,b,c,d=w[j]
            eq=[0]*len(names)
            for u in [a+b+c+d,a+c+d+b,a+d+b+c]:
                k,t=lookup(w[:j]+(u,)+w[j+1:])
                eq[k]+=t
            equations.append(eq)
    E=fmpq_mat(equations)
    rr,rank=E.rref()
    pivots=[next(j for j in range(E.ncols()) if rr[i,j]) for i in range(rank)]
    free=[j for j in range(E.ncols()) if j not in pivots]
    return names,rr,pivots,free
if __name__=='__main__':
    names,rr,pivots,free=reduce_basis()
    print(len(orbit_map()[2]),len(free),free)
    print([names[j] for j in free])
