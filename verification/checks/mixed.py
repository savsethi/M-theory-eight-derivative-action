from fractions import Fraction as F
from itertools import combinations,permutations
from collections import Counter
from pathlib import Path
from math import prod
import json, subprocess,sys,os
P=Path(os.environ['P'])
BG=Path(os.environ['BG'])/'action'
def read(k):return json.loads((P/(k+'.json')).read_text())
def tables():
    a=subprocess.check_output([sys.executable,'-B','candidate.py'],cwd=P/'goal-271/A',text=True)
    for line in a.splitlines():
        i,j,*w,v=line.split()
        if F(v): yield 0,3,F(v),w
    for w,v in read('goal-332/root/r2g4'):yield 0,2,F(v),w
    rules=read('goal-412/data/fit')['rules']
    for k,w in read('goal-332/root/free').items():
        if k[:2] in ['R7','G8']:yield 0,int(k[0]=='R'),F(rules[k]['origin']),w
    for nr,key in enumerate(['g080','g160','g240','G2R3']):
        for line in (BG/(key+'.txt')).read_text().splitlines():
            if not line or line[0]=='#':continue
            v,*t=line.split()
            assert ''.join(x[0] for x in t)=='R'*nr+'G'*(8-2*nr)
            yield 1,nr,F(v.replace('//','/'))/96,[x[2:] for x in t]
T=list(tables())
def test(q,magnetic=False):
    A=sum(v*v for v in q)
    if magnetic:
        K=[-6*A]+[48*A-72*v*v for v in q]
        blocks=[tuple(range(5)),(5,6),(7,8),(9,10)]
        blades=[tuple(j for b in blocks[1:] if b!=omit for j in b) for omit in blocks[1:]]
        scale=12
    else:
        K=[-12*A]+[6*A-18*v*v for v in q]+[3*A]
        blocks=[(0,1),(2,3),(4,5),(6,7),(8,9,10)]
        blades=[(0,1)+b for b in blocks[1:4]]
        scale=6
    sig=[-1]+[1]*10
    R={};G={}
    for b,k in zip(blocks,K):
        for i,j in permutations(b,2):
            R[i,j,i,j]=k*sig[i]*sig[j];R[i,j,j,i]=-R[i,j,i,j]
    for b,x in zip(blades,q):
        if not x:continue
        for w in permutations(b):G[w]=scale*x*(-1)**sum(i>j for i,j in combinations(w,2))
    for i in range(11):
        lhs=sum(sig[i]*sig[j]*R.get((i,j,i,j),0) for j in range(11))
        rhs=sum(F(v*v*prod(sig[t] for t in w),12) for w,v in G.items() if w[0]==i)-sum(F(v*v*prod(sig[t] for t in w),144) for w,v in G.items())
        assert lhs==rhs,(lhs,rhs)
    lines=[]
    for tab in (R,G):
        lines.append(str(len(tab)));lines.extend(' '.join(map(str,(*w,v))) for w,v in tab.items())
    for s,n,v,w in T:
        assert len(w)==8-n and set(Counter(''.join(w)).values())=={2}
        lines.append(' '.join(map(str,[len(w),n,*w])))
    z=subprocess.check_output([sys.argv[1]],input='\n'.join(lines)+'\n',text=True).splitlines()
    out=[Counter(),Counter()]
    tab={'_'.join(w):int(v) for (s,n,c,w),v in zip(T,z,strict=True) if s==n==0}
    words=read('goal-332/root/free')
    assert len(tab)==147
    electric.append([tab['_'.join(words[f'G8_{i:03d}'])] for i in range(147)])
    for (s,n,c,w),v in zip(T,z,strict=True):out[s][n]+=c*int(v)
    print('q',q,'K',K,flush=True)
    for i,b in enumerate(out):print(i,*[b[k] for k in range(3,-1,-1)],'total',sum(b.values()),flush=True)
    diff=sum(out[0].values())-sum(out[1].values())
    print('difference',diff,flush=True)
    if magnetic:
        from products import metric_product
        t,l=metric_product([(len(b),k) for b,k in zip(blocks,K)])
        a,b,c=basis(q)[1:]
        expect=12**8*(F(1423,36)*A**4-F(499,3)*a+108*b+180*c)
        assert all(96*sum(v.values())+t+4*l==expect for v in out)
        print('BG Eq. (E.2) W=0 checked',expect)
    return [sum(b.values()) for b in out]
if __name__=='__main__':
    print(Counter((s,n) for s,n,c,w in T))
    electric=[]
    samples=[(1,0,0),(1,1,0),(1,2,0),(1,1,1),(1,2,3)]
    from sympy import Matrix
    def basis(q):
        a,b,c=(i*i for i in q)
        x,y,z=a+b+c,a*b+a*c+b*c,a*b*c
        return x**4,x*x*y,y*y,x*z
    r=Matrix([test(q) for q in samples]);m=Matrix(list(map(basis,samples)))
    h=m[:4,:].inv()*r[:4,:]
    assert m*h==r
    print('coefficient pairs',h)
    assert h==Matrix([[v,v] for v in (23490,-536544,209952,-279936)])
    assert m[:4,:].det()==-108 and list(r[-1,:])==[-3887569728]*2
    assert m*m[:4,:].inv()*Matrix(electric[:4])==Matrix(electric)
    Path(__file__).with_name('electric.json').write_text(json.dumps(electric)+'\n')

    if len(sys.argv)>2:
        exe=sys.argv[1]
        sys.argv[1]=str(P)
        from products import metric_product
        sys.argv[1]=exe
        electric=[]
        for q in samples:test(q,True)
        assert m*m[:4,:].inv()*Matrix(electric[:4])==Matrix(electric)
        Path(__file__).with_name('magnetic.json').write_text(json.dumps(electric)+'\n')
