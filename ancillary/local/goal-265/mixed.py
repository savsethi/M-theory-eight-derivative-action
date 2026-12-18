"""Pair-contracted B_i basis, 025, with formal strengths and two Fourier curvatures."""
from branches import *
from collections import Counter,defaultdict
import itertools as it
sys.path.insert(0,str(P/'goal-025'))
from tensor_basis import B as patterns,B_COEFFICIENTS as weights
def curvature(q,h):
    r=Counter()
    for (a,),x in q.items():
        for (c,),y in q.items():
            for (b,d),v in h.items():
                if a==b or c==d:continue
                w=x*y*v*half
                r[a,b,c,d]+=w
                r[b,a,c,d]-=w
                r[a,b,d,c]-=w
                r[b,a,d,c]+=w
    return {k:v for k,v in r.items() if v}
def strength(q,f):
    return {(a,)+w:x*y*C.sign(w) for u,x in f.items() for w in it.permutations(u) for (a,),y in q.items()}
def combine(a,b):
    u,A=a
    v,B=b
    overlap=[i for i in u if i in v]
    ul=[u.index(i) for i in overlap]
    vl=[v.index(i) for i in overlap]
    left=[i for i,c in enumerate(u) if c not in v]
    right=[i for i,c in enumerate(v) if c not in u]
    name=''.join(u[i] for i in left)+''.join(v[i] for i in right)
    table=defaultdict(list)
    for k,x in A.items():
        t=tuple(k[i] for i in ul)
        table[t].append((tuple(k[i] for i in left),x*C.prod(C.g[i] for i in t)))
    if not name:
        return '',{():sum(x*y for k,y in B.items() for _,x in table.get(tuple(k[i] for i in vl),()))}
    out=Counter()
    for k,y in B.items():
        chunk=table.get(tuple(k[i] for i in vl))
        if chunk:
            suffix=tuple(k[i] for i in right)
            for prefix,x in chunk:out[prefix+suffix]+=x*y
    return name,{k:v for k,v in out.items() if v}
def schema(words):
    # minimize interface size across the central join
    scores=[]
    for i in (1,2,3):
        j,l=sorted({1,2,3}-{i})
        scores.append((len(set(words[0])^set(words[i])),i,j,l))
    _,i,j,l=min(scores)
    return i,j,l
def calc(k,F,h,limit=24):
    R={i:curvature(k[i],t) for i,t in h.items()}
    G={i:strength(k[i],v) for i,v in F.items() if i.bit_count()<=3}
    allowed=[]
    for i in R:
        for j in R:
            if i&j:continue
            for l in G:
                if l&(i|j):continue
                m=255^i^j^l
                if m not in G:continue
                if l.bit_count()%2 and ((min(next(iter(F[l]))[1:])<7)!=(min(next(iter(F[m]))[1:])<7)):continue
                allowed.append((i,j,l,m))
    for a,w in weights.items():
        if a>limit:continue
        t=patterns[a-1]
        i,j,l=schema(t)
        sets=[R,R,G,G]
        @cache
        def part(u,v,r,s):
            return combine((t[u],sets[u][r]),(t[v],sets[v][s]))
        z=Counter()
        for order in allowed:
            # stream the less reusable entries
            X=part(0,i,order[0],order[i])
            Y=part(j,l,order[j],order[l])
            if not X[1] or not Y[1]:continue
            val=combine(X,Y)[1][()]
            profile=''.join(str(b.bit_count()) for b in sorted(order[:2],key=int.bit_count)+sorted(order[2:],key=int.bit_count))
            z[profile]+=val*(1 if order[2].bit_count()%2 else -1)
        part.cache_clear()
        print('B',a,len(allowed),{s:str(Q(w,96)*x)for s,x in sorted(z.items())},flush=True)
        yield Q(w,96)*sum(z.values())
if __name__=='__main__':
    for n in range(3):
        print('hhCC / b4',n,sum(calc(*solve(panel(n))[:3])),flush=True)
