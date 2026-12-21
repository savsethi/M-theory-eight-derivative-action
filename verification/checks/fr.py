"""Exact parallel-flux evaluation in SSG-002 b4 units. Run python3 -B fr.py PROJECT."""
import sys,json,hashlib
from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from functools import cache
from math import prod,comb,perm
from collections import Counter
P=Path(sys.argv[1]).resolve()
def read(path):
    return json.loads((P/path).read_bytes())
# Only dictionary generation uses producer Python (as in ACTION.md).
sys.path.insert(0,str(P/'goal-271/A'))
from candidate import words,coef
fit=read('goal-412/data/fit.json')
raw=read('goal-332/root/free.json')
assert fit['free']==[] and len(raw)==579 and set(raw)==fit['rules'].keys()
assert not any(r['linear'] for r in fit['rules'].values())
def sector(name):
    return [(w,Q(fit['rules'][k]['origin'])) for k,w in sorted(raw.items()) if k.startswith(name+'_')]
rows={3:list(zip(words,map(lambda x: Q(str(x)),coef))),
      2:[(w,Q(q)) for w,q in read('goal-332/root/r2g4.json')],
      1:sector('R7'),0:sector('G8')}
assert list(map(len,rows.values()))==[30,120,172,147]
def components(w):
    left=set(range(len(w)))
    while left:
        active={left.pop()}
        while True:
            labels=set(''.join(w[i] for i in active))
            more={i for i in left if labels.intersection(w[i])}
            if not more:break
            active.update(more)
            left-=more
        yield sorted(active)
def parity(t):
    return (-1)**sum(a>b for a,b in combinations(t,2))
@cache
def eps(ws):
    if not ws:return 1
    if any(len(set(w))!=4 for w in ws):return 0
    # Relabel the first epsilon 0,1,2,3. A global permutation has even
    # multiplicity since every index occurs twice and each component has
    # an even number of strengths (checked separately at the call site).
    colors=dict(zip(ws[0],range(4)))
    def rec(todo):
        if not todo:return 1
        i=max(range(len(todo)),key=lambda i:sum(a in colors for a in todo[i]))
        w=todo[i]
        missing=[a for a in w if a not in colors]
        opts=sorted(set(range(4))-{colors[a] for a in w if a in colors})
        if len(opts)!=len(missing):return 0
        total=0
        for order in permutations(opts):
            colors.update(zip(missing,order))
            total+=parity(tuple(colors[a] for a in w))*rec(todo[:i]+todo[i+1:])
            for a in missing:del colors[a]
        return total
    return 24*rec(ws[1:])
def contract(w,r,d):
    # Unit curvature and unit Euclidean volume tensor on one connected block.
    labels=set(''.join(w))
    ans=0
    for flips in product((0,1),repeat=r):
        lab={a:a for a in labels}
        for (a,b,c,e),s in zip(w,flips):
            if s:c,e=e,c
            for x,y in [(a,c),(b,e)]:
                p,q=lab[x],lab[y]
                lab={k:(q if v==p else v) for k,v in lab.items()}
        forms=tuple(''.join(lab[a] for a in t) for t in w[r:])
        closed=len(set(lab.values())-set(''.join(forms)))
        ans+=(-1)**sum(flips)*d**closed*eps(forms)
    return ans
def term(w,r,k,h,x):
    # k=K_4, h=K_7, x=G^2/24. Any curvature sharing a component with G is in 4.
    assert set(Counter(''.join(w)).values())=={2} and all(len(t)==4 for t in w)
    total=x**((len(w)-r)//2)
    for I in components(w):
        u=[w[i] for i in I]
        j=sum(i<r for i in I)
        if (len(u)-j)%2:return 0  # orientation reflection
        v=contract(u,j,4)*k**j
        if len(u)==j:v+=contract(u,j,7)*h**j
        total*=v
    return total
def metric(k,h):
    edges=[k]*comb(4,2)+[h]*comb(7,2)
    tt=24**2*sum(e**4 for e in edges)+6*8**2*sum(a*a*b*b for a,b in combinations(edges,2))
    tt+=24*8**2*3*(comb(4,4)*k**4+comb(7,4)*h**4)
    L=sum(comb(4,j)*perm(4,2*j)*perm(7,8-2*j)*k**j*h**(4-j) for j in range(5))
    return tt,L
def action(k,h,x):
    tt,L=metric(k,h)
    out=[Q(tt+4*L,96)]
    print('k h x',k,h,x,'tt',tt,'L4',L,'metric',out[0])
    for r,table in rows.items():
        terms=[q*term(w,r,k,h,x) for w,q in table]
        out.append(sum(terms))
        print('R%dG%d'%(r,8-2*r),out[-1],'nonzero',sum(map(bool,terms)),'/',len(terms))
    print('sum',sum(out))
    return out
if __name__=='__main__':
    a=action(-4,1,-36)
    b=action(4,-1,36)
    assert a==b
