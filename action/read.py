"""Exact sparse reader for a single orthonormal point in mostly-plus signature."""
import json
from pathlib import Path
from fractions import Fraction as Q
from itertools import permutations,combinations,product
from collections import Counter,defaultdict
from functools import cache
from math import prod
def sign(s):return (-1)**sum(i>j for i,j in combinations(s,2))
def records():
 seen=set()
 for s in Path(__file__).with_name('couplings.jsonl').read_text().splitlines():
  r=json.loads(s);key=r['id'];o=r['operator']
  assert r['version']=='1.0' and key.startswith(r['sector']+'_') and key not in seen
  seen.add(key);assert str(Q(r['coefficient']))==r['coefficient']
  if r['encoding']!='formula':
   labels=Counter();weight=length=0
   for k,d,gs in blocks(r):
    weight+=len(d)+(2 if k=='R' else 1)
    labels.update(d)
    for g,n in zip(gs,([2,2] if k=='R' else [4]),strict=True):
     assert len(g)<=n
     labels.update(g);length+=n-len(g)
   assert weight==8 and labels[-1]<=1
   assert length+labels.pop(-1,0)==(11 if 'blocks' in o else 0)
   assert set(labels.values())=={2}
  yield r
def blocks(r):
 o=r['operator']
 for k,b in zip(o['tensors'],o.get('slots',o.get('blocks')),strict=True):
  if isinstance(b,str):yield k,b[:-4],([b[-4:-2],b[-2:]] if k=='R' else [b[-4:]])
  else:yield k,b[0],b[1]
@cache
def split(b,n):
 return [(v,w,sign(v+w)) for v in permutations(b,n) for w in [tuple(i for i in b if i not in v)]]
def reader(R,jet,dR):
 @cache
 def entries(k,nd,lens):
  forjet={():R,**dR} if k=='R' else jet
  a=[]
  for d,f in forjet.items():
   if len(d)!=nd:continue
   for b,x in f.items():
    if not x:continue
    if k=='R' and (b[0]>=b[1] or b[2]>=b[3]):continue
    groups=(b[:2],b[2:]) if k=='R' else (b,)
    assert all(tuple(sorted(set(g)))==g for g in groups)
    for z in product(*(split(u,n) for u,n in zip(groups,lens))):
     v=d+sum((i for i,j,s in z),());w=sum((j for i,j,s in z),())
     if len(set(w))==len(w):a.append((v,w,Q(x)*prod(s for i,j,s in z)))
  return a
 def value(r):
  coeff=Q(r['coefficient'])
  if not coeff:return Q(0)
  rows=[]
  for i,(k,d,g) in enumerate(blocks(r)):
   a=entries(k,len(d),tuple(map(len,g)))
   if not a:return Q(0)
   rows.append((i,tuple(d)+sum(map(tuple,g),()),a))
  # Multiply in an order minimizing the number of open contractions.
  seen=set();phase=1;state={((),()):Q(1)};live=()
  while rows:
   j=min(range(len(rows)),key=lambda j:(len(seen.symmetric_difference(set(rows[j][1]))),len(rows[j][2])))
   idx,edges,a=rows.pop(j)
   phase*=(-1)**(len(a[0][1])*sum(len(b[0][1]) for i,_,b in rows if i<idx))
   shared=tuple(k for k in live if k in edges)
   table=defaultdict(list)
   for v,w,x in a:
    u=dict(zip(edges,v))
    if any(u[k]!=i for k,i in zip(edges,v)):continue
    # One minus for each time contraction, including a trace within one tensor.
    factor=(-1)**sum(u[k]==0 for k in set(edges) if k in seen or edges.count(k)==2)
    table[tuple(u[k] for k in shared)].append((u,w,x*factor))
   for k in edges:seen.symmetric_difference_update([k])
   nxt=tuple(sorted(seen));out=defaultdict(Q)
   for (v,b),x in state.items():
    u=dict(zip(live,v))
    for f,w,y in table[tuple(u[k] for k in shared)]:
     if set(b).intersection(w):continue
     m=u|f;out[tuple(m[k] for k in nxt),tuple(sorted(b+w))]+=x*y*sign(b+w)
   state={a:x for a,x in out.items() if x};live=nxt
  assert live in [(),(-1,)]
  return coeff*phase*sum((x*sign(b+v) for (v,b),x in state.items() if len(set(b+v))==len(b+v)),Q(0))
 return value
def density(R,jet,dR,C,ids=None):
 from grouped import grouped
 result={};group=None;evaluate=reader(R,jet,dR)
 for r in records():
  key=r['id']
  if ids is not None and key not in ids:continue
  if r['encoding']=='formula':
   if group is None:group=grouped(R,jet,C)
   result[key]=group[key]
  else:result[key]=evaluate(r)
 if ids is not None and set(ids)!=set(result):raise KeyError(set(ids)-set(result))
 return result
