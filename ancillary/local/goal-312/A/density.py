"""Sparse orthonormal contraction of the two new densities. Feed geometric jet components."""
from itertools import permutations,combinations,product
from pathlib import Path
from fractions import Fraction
from functools import cache
from math import prod
import json
home=Path(__file__).resolve().parent
def load(name):
    return [(Fraction(v),tuple(w)) for v,w in json.loads((home/name).read_text())]
def spec(word):
    hh=len(word)==11
    n=1 if hh else 3
    owners=(0,0,1,1,2,3,4) if hh else (0,1,2,3,4)
    edge=[[]for _ in owners];d=[[]for _ in range(5)]
    for j in range(n,len(word),2):
        for k in word[j:j+2]:
            if k<len(owners):edge[k].append((j-n)//2)
            else:d[word[k-len(owners)]].append((k,(j-n)//2))
    return [(tuple(i for _,i in sorted(d[l])),tuple(tuple(edge[j])for j,k in enumerate(owners) if k==l))for l in range(5)]
@cache
def order(blade,n):
    out=[]
    for cut in permutations(blade,n):
        rest=tuple(i for i in blade if i not in cut)
        out.append((cut,rest,sg(cut+rest)))
    return out
def sg(w):return (-1)**sum(a>b for a,b in combinations(w,2))
def records(jet,key):
    ds,es=key
    labels=ds+sum(es,())
    rows=[]
    for w,T in jet.items():
        if len(w)!=len(ds):continue
        for b,x in T.items():
            if not x:continue
            if len(es)==2:
                if b[0]>=b[1] or b[2]>=b[3]:continue
                for (a,r,u),(c,s,v) in product(order(b[:2],len(es[0])),order(b[2:],len(es[1]))):
                    rows.append((w+a+c,r+s,x*(u*v)))
            else:
                assert tuple(sorted(set(b)))==b
                for a,r,u in order(b,len(es[0])):rows.append((w+a,r,x*u))
    return labels,rows
def join(tabs,metric,branch):
    if any(not t[1]for t in tabs):return
    sorted_ids=sorted(range(5),key=lambda i:len(tabs[i][1]))
    phase=(-1)**sum(len(tabs[i][1][0][1])*len(tabs[j][1][0][1])for i,j in combinations(sorted_ids,2)if i>j)
    seen=set()
    index=[]
    for j in sorted_ids:
        ds,rows=tabs[j]
        back=[i for i,k in enumerate(ds)if k in seen]
        tab={}
        for u,r,x in rows:
            if len(set(r))!=len(r):continue
            a=tuple(u[i]for i in back)
            tab.setdefault(a,[]).append((dict(zip(ds,u)),r,x,prod(metric[i]for i in a)))
        index.append((tuple(ds[i]for i in back),tab))
        seen.update(ds)
    xs=[None]*5
    def step(j,rest,ind,w):
        if j==5:
            branch(xs,w*sg(rest))
            return
        ds,tab=index[j]
        for t,r,x,s in tab.get(tuple(ind[k]for k in ds),()):
            if any(a in rest for a in r):continue
            xs[sorted_ids[j]]=x
            step(j+1,rest+r,ind|t,w*s)
    step(0,(),{},phase)
def evaluate(R,J,metric=(-1,)+(1,)*10):
    # R={ordered derivative tuple: ordinary all-lower R components}, same J as 270.
    vals=[]
    for name,slots in [('solution.json',[R]*2+[J]*3),('csolution.json',[J]*5)]:
        result=0
        for v,w in load(name):
            if not v:continue
            def plus(xs,s):
                nonlocal result
                a=prod(xs)*s*v.numerator
                result+=Fraction(a,v.denominator) if isinstance(a,int) else a/v.denominator
            join([records(x,k) for x,k in zip(slots,spec(w))],metric,plus)
        vals.append(result)
    return tuple(vals)
