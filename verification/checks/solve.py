"""Reconstruct the full system, measure exactly which individual errors survive."""
import json,random
from pathlib import Path
from flint import fmpq as Q, fmpq_mat as Mat, nmod_mat as Mod
from collections import Counter
P=Path(__file__).resolve().parents[1]/'local'
def read(k):return json.loads((P/'goal-412/data'/(k+'.json')).read_text())
def total(t):return sum(map(total,t.values()),Q(0)) if isinstance(t,dict) else Q(t)
def row(r):
    a=list(map(Q,r['response']))
    if 'M' in r:a=list(map(Q,r['M']))+a
    elif r['sector']=='R7':a=a+[Q(0)]*407
    else:a=[Q(0)]*172+a+[Q(0)]*147
    assert len(a)==579
    b=total(r['terms'])
    assert b==Q(r['B']) and Q(r['Y'])-b==Q(r['D'])
    return a+[Q(r['Y'])-b]
blocks={'prior7':read('../../goal-392/data/ledger7'),'prior8':read('../../goal-392/data/ledger8'),'mixed':read('new7'),'odd':read('../A/rows'),'eight':read('new8')[:-11],'vector':read('new8')[-11:]}
fit=sum(blocks.values(),[])
extra=read('controls')+read('screen_test')+[read('postcheck')]
for tag in ('hold','extra_hold','challenge_hold','reserve24_hold'):
    r=read('../A/'+tag);extra.append(r.get('row',r))
rows=fit+extra
assert (len(fit),len(rows))==(656,669)
a=list(map(row,rows))
def name(i):return rows[i]['name']
groups=sum(([k]*len(v) for k,v in blocks.items()),[])+['reserve']*13
prime=1000000007
def mod(x):return int(x.p)*pow(int(x.q),-1,prime)%prime
A=[[mod(x) for x in line[:-1]] for line in a]
def rank(I):return Mod([A[i] for i in I],prime).rank()
print('prior, prior + new seven, pre-vector, fitted ranks',*[rank(range(i)) for i in (282,547,645,656)])
rng=random.Random(94431)
selected=[];sol=[]
for l,h in [(0,172),(172,432),(432,579)]:
    pool=[i for i in range(656) if ('M' in rows[i])==(l==432) and any(A[i][l:h])]
    rng.shuffle(pool)
    T=Mod([A[i][l:h] for i in pool],prime).transpose()
    R,k=T.rref()
    assert k==h-l
    j=[pool[next(i for i,t in enumerate(r) if t)] for r in R.table()]
    m=Mat([a[i][l:h] for i in j])
    b=Mat([[a[i][-1]-sum(x*y for x,y in zip(sol,a[i][:l]))] for i in j])
    val=m.solve(b)
    assert m*val==b
    selected+=j;sol+=val.entries()
    print('block',l,h,'det',Mod([A[i][l:h] for i in j],prime).det(),'denominators > 20 digits',sum(len(str(x.q))>20 for x in val.entries()),'max digits',max(len(str(x.q)) for x in val.entries()))
assert Mat(a)*Mat([[x] for x in sol+[-1]])==Mat(669,1)
f=read('fit')
keys=[f'{k}_{i:03d}' for k,n in [('R7',172),('C7',260),('G8',147)] for i in range(n)]
assert not f['free'] and [Q(f['rules'][k]['origin']) for k in keys]==sol
print('all 579 coefficients agree, all 669 exact residuals vanish')
w=read('dual4')
assert len(set(map(name,range(656))))==656
assert set(w)<=set(map(name,range(656)))
target=next(i for i in range(656) if name(i)=='probe4')
t=[Q(0)]*432+a[target][432:579]
value=sum(x*y for x,y in zip(t,sol))
assert Mat([[Q(w.get(name(i),0)) for i in range(656)]])*Mat(a[:656])==Mat([t+[value]])
print('probe4 exact dual verified',len(w),'weights')
# Express all dependent rows and an alternative probe dual in our own pivot basis.
other=[i for i in range(669) if i not in selected]
m=Mat([a[i][:-1] for i in selected])
b=Mat([a[i][:-1] for i in other]+[t])
c=m.transpose().solve(b.transpose()).transpose()
assert c*m==b
assert (c*Mat([[a[i][-1]] for i in selected])).entries()==[a[i][-1] for i in other]+[value]
print('alternative dual nonzeros',sum(bool(x) for x in c.table()[-1]))
for limit in (656,669):
    H=[v for i,v in zip(other,c.table()) if i<limit]
    critical=[i for i,col in zip(selected,zip(*H)) if not any(col)]
    print(limit,'essential',len(critical),sorted(Counter(groups[i] for i in critical).items()))
    print('example critical',[(k,next(name(i) for i in sorted(critical) if groups[i]==k)) for k in sorted(set(groups[i] for i in critical))])
    if limit==669:print("essential names",[name(i) for i in sorted(critical)])
    cols=[j for j,i in enumerate(selected) if groups[i]=='vector']
    assert len(cols)==11
    sub=Mat([[v[j] for j in cols] for v in H])
    print('vector residual rank',sub.rank(),'nullity',11-sub.rank())
    if limit==669:
        # Sparse coherent error supported on at most four vector entries.
        V,k=sub.rref()
        W=V.table()[:k]
        piv=[next(i for i,x in enumerate(v) if x) for v in W]
        j=next(i for i in range(11) if i not in piv)
        err=[Q(0)]*11;err[j]=Q(1)
        for i,v in zip(piv,W):err[i]=-v[j]
        assert sub*Mat([[x] for x in err])==Mat(len(H),1)
        print('invisible RHS shifts', {name(selected[i]):str(e) for i,e in zip(cols,err) if e})
        # Refitting d alone suffices. Test the perturbation in all 669 rows.
        errors={selected[i]:e for i,e in zip(cols,err) if e}
        delta=Mat([a[i][432:579] for i in selected[432:]]).solve(Mat([[errors.get(i,0)] for i in selected[432:]]))
        assert Mat([v[432:579] for v in a])*delta==Mat([[errors.get(i,0)] for i in range(669)])
        print('affected d',sum(map(bool,delta.entries())))
# Does a comparison in the projected quotient detect the surviving vector shifts?
cert=read('../../goal-187/primary-form-image')
projection=Mat([[Q(v.get(str(i),0)) for i in range(147)] for v in cert['quotient_rows']])
direct=Mat([a[i][432:579] for i in selected[432:]])
variations=direct.solve(Mat([[int(i==selected[col]) for col in cols] for i in selected[432:]]))
assert variations.ncols()==11
test=projection*variations
joint=Mat(sub.table()+test.table())
print("comparison rank",test.rank(),"joint rank",joint.rank(),"residual",11-joint.rank(),"pair hits",sum(map(bool,(projection*delta).entries())))
print("pair images", [(n,str(y)) for n,y in zip(cert['free_coordinates_zero_based'],(projection*delta).entries()) if y][:2])
print("rank omitting all vector tests, after adding comparison",432+Mat([r[432:579] for i,r in enumerate(a) if groups[i]!='vector']+projection.table()).rank())
electric=Mat(json.loads(Path(__file__).with_name('electric.json').read_text()))
extended=Mat(joint.table()+(electric*variations).table())
print('with electric',extended.rank(),'residual',11-extended.rank(),'pair hits',sum(map(bool,(electric*delta).entries())))
print('pair electric',list(map(str,(electric*delta).entries()))[:2])
assert sub.rank()==3 and test.rank()==1 and extended.rank()==joint.rank()==4
assert not any((projection*delta).entries()) and not any((electric*delta).entries())
magnetic=Mat(json.loads(Path(__file__).with_name('magnetic.json').read_text()))
full=Mat(extended.table()+(magnetic*variations).table())
print('with magnetic',full.rank(),'residual',11-full.rank(),'pair hits',sum(map(bool,(magnetic*delta).entries())))
constraints=full.table()
todo=[]
for j,col in sorted(enumerate(cols),key=lambda jc:name(selected[jc[1]])):
    e=[int(i==j) for i in range(11)]
    if Mat(constraints+[e]).rank()>Mat(constraints).rank():
        todo.append(name(selected[col]))
        constraints.append(e)
assert Mat(constraints).rank()==11
print('sufficient separate tests with all projections',todo)
idx={name(i):i for i in range(656)}
prime=1000003
for b,l,h in [('R7',0,172),('C7',172,432),('G8',432,579)]:
    d=read('minor')[b]
    v=Mod([[mod(x) for x in a[idx[i]][l:h]] for i in d['rows']],prime)
    print(b,'original determinant',v.det())
    assert int(v.det())==d['det']
