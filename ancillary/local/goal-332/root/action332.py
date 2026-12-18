"""Normalized local insertion in b4 units. See ../ACTION.md. Fresh Lorentz process."""
from pathlib import Path
import sys,json
from fractions import Fraction as Q
from functools import cache
from math import prod
from itertools import combinations
here=Path(__file__).resolve().parent
import os
project=Path(os.environ.get('P',here.parents[1]))
sys.path.insert(0,str(project/'goal-312/root'))
import action312 as a
sig=(-1,)+(1,)*10
def read(file):return json.loads((here/file).read_text())
def words(file):return [(w,Q(x)) for w,x in read(file+'.json')]
def even_word(g,nr):
    t=['']*(1+max(max(e) for e in g))
    for j,(x,y) in enumerate(g):
        t[x]+=chr(97+j);t[y]+=chr(97+j)
    return [t[2*i]+t[2*i+1] for i in range(nr)]+t[2*nr:]
def odd_spec(w,curved):
    owners=(0,0,1,2,3,4,5) if curved else tuple(range(7))
    edges=[[] for _ in range(8)]
    for j,(b,c) in enumerate(zip(w[1::2],w[2::2],strict=True)):
        edges[b].append(j);edges[c].append(j)
    assert len(edges[7])<=1
    return [((tuple(edges[7]) or (-1,)) if i==w[0] else (),
             tuple(tuple(edges[j]) for j,h in enumerate(owners) if h==i)) for i in range(max(owners)+1)]
def exterior(tabs,metric=sig):
    # Store wedges in owner order. An unpaired derivative enters at the end.
    if any(not t for _,t in tabs):return 0
    order=sorted(range(len(tabs)),key=lambda i:len(tabs[i][1]))
    seen=set();tables=[]
    for i in order:
        ds,t=tabs[i]
        shared=tuple(j for j in ds if j in seen)
        index={}
        for p,b,x in t:
            if len(set(b))!=len(b):continue
            u=dict(zip(ds,p,strict=True))
            common=tuple(u[j] for j in shared)
            index.setdefault(common,[]).append((u,b,x*prod(metric[j] for j in common)))
        tables.append((shared,index))
        seen.update(ds)
    rem=[()]*len(tabs)
    def step(i,used,edges):
        if i==len(tabs):
            indices=sum(rem,())+((edges[-1],) if -1 in edges else ())
            return a.odd.sg(indices) if len(set(indices))==11 else 0
        ds,t=tables[i];z=0
        for p,b,x in t.get(tuple(edges[j] for j in ds),()):
            if used.intersection(b):continue
            rem[order[i]]=b
            z+=x*step(i+1,used.union(b),edges|p)
        return z
    return step(0,set(),{})
def parameters():
    """One named parameter per remaining presentation word. See the rank qualifications."""
    return {k:w for k,w in read('free.json').items() if k not in dependent()}

def dependent():
    return {f'{tag}_{int(i):03d}':r for tag,z in read('constraints.json').items() for i,r in z.items()}

def complete(free):
    """Expand the 569 independent coordinates into the 579 multipliers."""
    if set(free)!=set(parameters()):raise ValueError('Supply every free coordinate explicitly')
    v={k:Q(x) for k,x in free.items()}
    for k,row in dependent().items():
        v[k]=Q(row[-1])-sum(Q(t)*v[k[:3]+f'{j:03d}'] for j,t in enumerate(row[:-1]) if Q(t) and k!=k[:3]+f'{j:03d}')
    return v
def density(dyads,jet,dR,potential,*,jet_order,free=None):
    if tuple(a.action271.action.C.g)!=sig:raise RuntimeError('Use a fresh Lorentz process')
    if jet_order!=4 or () not in jet or dR is None or potential is None:raise ValueError('require G through order 4, dR and C (explicit {} for zero)')
    if any(len(k)>4 for k in jet) or any(len(k)!=1 for k in dR):raise ValueError('invalid derivative prefix')
    if any(len(b)!=4 or tuple(sorted(set(b)))!=b for f in jet.values() for b in f):raise ValueError('ascending form indices required')
    R=a.action271.action.geometry(dyads,None)[0]
    out=a.evaluate(dyads,jet,dR,potential)
    del out['G6_section']
    J=a.expandjet(jet)
    def even(w,nr):
        tensors=[R]*nr+[J[len(b)-4] for b in w[nr:]]
        return a.contract(w,tensors,sig) if all(tensors) else 0
    @cache
    def table(curvature,spec):
        return a.odd.records({():R,**dR} if curvature else jet,spec)
    def odd(w,curved):
        return exterior([table(curved and i==0,key) for i,key in enumerate(odd_spec(w,curved))])
    for name,nr in [('r2g4',2),('g6fit',0)]:
        out[name]=sum(v*even(w,nr) for w,v in words(name))
    out['rg5']=sum(v*odd(w,True) for w,v in words('rg5'))
    unresolved=parameters()
    if free is None:
        return out,tuple(unresolved)
    if set(free)!=set(unresolved):raise ValueError('Require every free coordinate, or omit the entire map for the known part')
    free=complete(free)
    for name,w in read('free.json').items():
        v=Q(free[name])
        out[name]=0 if not v else v*(odd(w,False) if name.startswith('C7') else even(w,int(name.startswith('R7'))))
    return out,()
@cache
def equations(sector):
    if sector in ('R7','C7'):
        return tuple(r for r in read('ledger7.json') if r['sector']==sector)
    file={'R2G4':'rows','RG5':'oddrows','G6':'g6rows'}[sector]
    return tuple(json.loads(l) for l in (here/(file+'.jsonl')).read_text().splitlines())
def leading(sector,index,free=None):
    if sector in ('R7','C7'):
        row=(read('alt7.json')['responses'] if sector=='R7' else read('odd7X.json'))[index]
        c=complete({k:0 for k in parameters()} if free is None else free)
        return sum(Q(x)*c[f'{sector}_{j:03d}'] for j,x in enumerate(row))
    key={'R2G4':'r2g4','RG5':'rg5','G6':'g6fit'}[sector]
    return sum(Q(x)*v for x,(_,v) in zip(equations(sector)[index]['response'],words(key),strict=True))
def inherited(sector,index):return Q(equations(sector)[index]['B'])
def physical(sector,index):return Q(equations(sector)[index]['Y'])
def tree(sector,index):return inherited(sector,index)+leading(sector,index)
if __name__=='__main__':
    assert leading('R2G4',26)==Q(112146175,2)
    for tag in ('R2G4','RG5','G6','R7','C7'):
        for j in (0,-1):assert tree(tag,j)==physical(tag,j)
    out,free=density([],{():{}},{},{},jet_order=4)
    assert not any(out.values()) and free
    print('zero density, missing',len(free),'first signed contact',leading('R2G4',26))
