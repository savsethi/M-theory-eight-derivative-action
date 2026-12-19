import json,itertools
from pathlib import Path
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256

def dot(x,y):return sum(a*b*(-1 if i in (0,2) else 1) for i,(a,b) in enumerate(zip(x,y)))
def dy(x,y):
 a,b,c,d=(u*v/2 for u in x for v in y)
 return (-a-d,b+c,b-c,a-d)+(0,)*7
def det(x,y):return x[0]*y[1]-x[1]*y[0]
def unit(i):return tuple(int(j==i) for j in range(11))
def mul(x,y):return tuple(x*z for z in y)
@cache
def chart(L,R):
 p=list(map(dy,L,R))
 assert all(not dot(q,q) for q in p) and not any(map(sum,zip(*p)))
 s=[]
 for k in range(2,len(p)//2+1):
  for t in itertools.combinations(range(len(p)),k):
   if k*2==len(p) and t[0]:continue
   q=tuple(map(sum,zip(*(p[j] for j in t))))
   s.append(-dot(q,q))
 assert len(s) in (56,119) and all(s)
 basis=[]
 for l,r,q in zip(L,R,p):
  def e(i,ref):
   t=(l,r)[i-2]
   v=next(v for v in ref if det(v,t))
   return mul(1/det(v,t),dy(v,r) if i==2 else dy(l,v))
  b={i:unit(i) for i in range(4,11)}
  for i in (2,3):
   a=b[i]=e(i,[(0,-1),(-1,0)])
   z=e(i,[(1,17),(2,39)])
   assert not dot(q,a) and not dot(a,a)
   assert all((a[t]-z[t])*q[u]==(a[u]-z[u])*q[t] for t,u in itertools.combinations(range(4),2))
  assert 2*dot(b[2],b[3])==1
  basis.append(b)
 return p,basis,dict(angle=L,square=R,s=s)

def decode(row,shift=0):
 L,R=(tuple(tuple(map(Q,a)) for a in row[k]) for k in ('angle','square'))
 p,b,c=chart(L,R)
 w=row['labels']
 assert sha256(json.dumps([w,c],default=str,sort_keys=True,separators=(',',':')).encode()).hexdigest()==row['state_sha256']
 waves=[];ns=0;nh=0
 for j,(t,q,v) in enumerate(zip(w,p,b,strict=True)):
  if t[0]==-1:
   _,i,k=t
   assert i!=k and i>=4 and k>=4
   pol=[tuple(a+d for a,d in zip(v[i],v[k])),tuple((a-d)*Q(1,2) for a,d in zip(v[i],v[k])),unit(-1)]
   nh+=1
  else:
   pol=[tuple(a+(shift*q[m] if i<4 else 0) for m,a in enumerate(v[i])) for i in t]
   ns+=sum(i<4 for i in t)
   if len(t)==2:
    nh+=1
    if t[0]==t[1]:
     assert t[0]<4
     ns-=2 # the symmetric sum, giving 2 vv
    pol.append(unit(-1))
   else:assert len(t)==len(set(t))==3
  if nh>j:assert not dot(pol[0],pol[1])
  assert all(not dot(q,x) for x in pol)
  waves.append([q,*pol])
 assert ns%2==0
 waves[0][1]=mul(2**(ns//2),waves[0][1])
 return (f'1000033 {len(p)} {nh} 0 0\n'+''.join(' '.join(map(str,v))+'\n' for wave in waves for v in wave)).encode()

if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("states.json").read_text())
    distinct = set()
    for w in data["waves"].values():
        row = dict(data["charts"][w["chart"]], labels=w["labels"], state_sha256=w["hash"])
        distinct.add(decode(row))
    assert len(distinct) == 658
    print(len(distinct), "distinct wave configurations on", len(data["charts"]), "charts")
