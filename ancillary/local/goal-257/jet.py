"""Sparse eleven-dimensional orthonormal-frame evaluator. See README.md for the section."""
from itertools import permutations,product
from math import prod
from fractions import Fraction as Q
from pathlib import Path
import json
import currents as C
terms=json.loads(Path(__file__).with_name('lift.txt').read_text().splitlines()[-1])['terms']
def decode(t):
    a,b,c,d=t['slots']
    D=[[] for i in range(5)]
    D[b].append(4)
    D[c].append(5)
    D[d].append(5)
    edges=[[] for i in range(5)]
    for n,(i,j) in enumerate(t['edges']):
        edges[i].append(n)
        edges[j].append(n)
    parity=4-a+sum(len(edges[i])+sum(3-len(edges[j]) for j in range(i)) for i in range(5) if i!=a)
    edges[a].insert(0,4)
    return 4*Q(t['weight'])*(-1)**parity,[(tuple(ds),tuple(es)) for ds,es in zip(D,edges)]
def records(jet,key):
    # jet = {ordered outer-to-inner derivative tuple: {ascending four-tuple: component}}
    ds,es=key
    out=[]
    for idx,G in jet.items():
        if len(idx)!=len(ds):continue
        for blade,x in G.items():
            assert len(blade)==4 and tuple(sorted(set(blade)))==blade
            for cut in permutations(blade,len(es)):
                rest=tuple(i for i in blade if i not in cut)
                out.append((tuple(zip(ds+es,idx+cut)),rest,x*C.sign(cut+rest)))
    return out
def contract(tables,metric):
    # Order of epsilon blocks is fixed. Contracted labels occur twice.
    def visit(i,used,slots,v):
        if i==5:
            assert len(used)==11 and len(slots)==6
            return v*C.sign(used)
        z=0
        for labels,rest,x in tables[i]:
            if any(a in used for a in rest):continue
            k=slots.copy()
            f=v*x
            for name,axis in labels:
                if name in k:
                    if k[name]!=axis:break
                    f*=metric[axis]
                else:k[name]=axis
            else:z+=visit(i+1,used+rest,k,f)
        return z
    return visit(0,(),{},1)
def evaluate(jets,polarized=False,metric=(-1,)+(1,)*10):
    """Return density / b4. One jet or list of five jets for full polarization."""
    if not polarized:jets=[jets]
    assert len(jets)==(5 if polarized else 1) and len(metric)==11 and all(abs(x)==1 for x in metric)
    memo={}
    def table(i,key):
        if (i,key) not in memo:memo[i,key]=records(jets[i],key)
        return memo[i,key]
    out=[]
    for t in terms:
        w,keys=decode(t)
        z=0
        for order in (permutations(range(5)) if polarized else [(0,)*5]):
            z+=contract([table(i,k) for i,k in zip(order,keys)],metric)
        out.append(w*z)
    return out
def wave(p,B):
    G=C.wedge(p,{tuple(B):1})
    return {idx:C.mul(prod(p[i,] for i in idx),G) for n in range(4)
            for idx in product([i for i, in p],repeat=n)}
if __name__=='__main__':
    P=[(15,0,0,15),(15,0,0,-15),(-5,-5,0,0),(-12,0,-12,0),(-13,5,12,0)]
    B=[(8,9,10),(4,5,10),(6,7,8),(7,8,9),(7,9,10)]
    jets=[wave(C.vec(p),b) for p,b in zip(P,B)]
    z=evaluate(jets,True)
    print('direct epsilon',list(map(str,z)),sum(z),flush=True)
    assert sum(z)==-12101400000
