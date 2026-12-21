"""Independent rank lower bounds in the octic columns, modulo a prime."""
import json
from pathlib import Path
from flint import fmpq, nmod_mat
p=1000003
base=Path(__file__).resolve().parent
local=base.parent/'local'
def read(k):return json.loads((local/k).read_text())
def mod(t):
    v=fmpq(t)
    return int(v.p)*pow(int(v.q),-1,p)%p
def mat(a):return nmod_mat([list(map(mod,row)) for row in a],p)
def rank(a):return mat(a).rank()
d=read('goal-412/data/minor.json')
def j(k):return read('goal-412/data/'+k+'.json')
rows=read('goal-392/data/ledger7.json')+read('goal-392/data/ledger8.json')+j('new7')+read('goal-412/A/rows.json')+j('new8')
m={r['name']:r['response'] for r in rows}
for name,v in d.items():
    a=mat([m[i] for i in v['rows']])
    print(name,'modular determinant',a.det())
    assert int(a.det())==v['det']
rest=j('controls')+j('screen_test')+[j('postcheck')]
for tag in ('hold','extra_hold','challenge_hold','reserve24_hold'):
    r=read('goal-412/A/'+tag+'.json')
    rest.append(r.get('row',r))
assert len(rest)==13
A=[r['response'] for r in rows[:-11] if 'M' in r]
print('initial rank',rank(A))
for addition in [[r['response'] for r in rest if 'M' in r],[[v.get(str(i),'0') for i in range(147)] for v in read('goal-187/primary-form-image.json')['quotient_rows']],json.loads((base/'electric.json').read_text()),json.loads((base/'magnetic.json').read_text())]:
    A+=addition
    print('augmented rank',rank(A))
extra=[]
for r in rows[-11:]:
    n=rank(A)
    A.append(r['response'])
    if rank(A)>n:extra.append(r['name'])
print('additional vector rows',extra)
assert rank(A)==147
