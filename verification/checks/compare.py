"""Exact algebraic projection; run from any directory. Only stdlib."""
import itertools as it
import json
from pathlib import Path
from collections import defaultdict, Counter
from fractions import Fraction as Q

base = Path(__file__).resolve().parents[1]
ssg = base / 'local'
bg = base / 'bg/action'
out = Path(__file__).resolve().parent

def read(relative):
    return json.loads((ssg / relative).read_text())

def sparse(row):
    return [Q(row.get(str(i), 0)) for i in range(147)]

def parity(sequence):
    return (-1)**sum(x > y for i,x in enumerate(sequence) for y in sequence[i+1:])

pairs = list(it.combinations(range(8), 2))

def adjacency(edges):
    a = [[0]*8 for i in range(8)]
    for (x,y),n in zip(pairs,edges):
        a[x][y] = a[y][x] = n
    return a

def signature(a):
    return [tuple(sorted(row)) for row in a]

def identify(a,b):
    sa,sb = signature(a),signature(b)
    if sorted(sa)!=sorted(sb): return None
    compat = [[j for j in range(8) if sa[i]==sb[j]] for i in range(8)]
    order = sorted(range(8), key=lambda i:len(compat[i]))
    p = [-1]*8
    def find(depth):
        if depth==8: return tuple(p)
        i=order[depth]
        for j in compat[i]:
            if j in p: continue
            if any(a[i][k]!=b[j][p[k]] for k in range(8) if p[k]!=-1): continue
            p[i]=j
            res=find(depth+1)
            if res is not None: return res
            p[i]=-1
        return None
    return find(0)

def parse_word(word):
    labels=defaultdict(list)
    for i,w in enumerate(word):
        assert len(w)==len(set(w))==4
        for k,x in enumerate(w): labels[x].append((i,k))
    assert len(labels)==16 and all(len(x)==2 for x in labels.values())
    slots=[[] for i in range(8)]
    a=[[0]*8 for i in range(8)]
    for x,((i,k),(j,l)) in labels.items():
        assert i!=j
        a[i][j]+=1; a[j][i]+=1
        slots[i].append((k,j,x)); slots[j].append((l,i,x))
    return a, slots

def signed_graph(word):
    a,slots=parse_word(word)
    for j,b in catalogue_by_signature[tuple(sorted(signature(a)))]:
        p=identify(a,b)
        if p is None: continue
        # Reorder each input four-form by mapped endpoint, then by edge label.
        # Parallel label ordering chosen consistently at both ends, so its arbitrary
        # permutation cancels. Remaining edge labels are dummy pairs.
        sign=1
        for terms in slots:
            seq=[k for k,v,label in sorted(terms,key=lambda t:(p[t[1]],t[2]))]
            sign*=parity(seq)
        return j,sign
    raise ValueError(f'No matching graph for {word}')

def graph_word(edges):
    slots=['']*8
    for v,(x,y) in enumerate(e for e,n in zip(pairs,edges) for _ in range(n)):
        slots[x]+=chr(97+v);slots[y]+=chr(97+v)
    return slots

basis=read('goal-024/flux_basis.json')
cat=read('goal-024/flux_graphs.json')
assert list(map(tuple,cat['edge_slots']))==pairs
assert basis['basis_graph_indices']==read('goal-129/flux-tomography-certificate.json')['basis_graph_indices']
cat_adj=list(map(adjacency,cat['graphs']))
catalogue_by_signature=defaultdict(list)
for j,a in enumerate(cat_adj): catalogue_by_signature[tuple(sorted(signature(a)))].append((j,a))
for j,g in enumerate(cat['graphs']): assert signed_graph(graph_word(g))==(j,1)
qdata=read('goal-187/primary-form-image.json')
quots=list(map(sparse,qdata['quotient_rows']))
met=list(map(sparse,read('goal-024/flux_scheme_maps.json')['metric_pure_flux_image_basis']))
form=list(map(sparse,qdata['form_image_rows']))
dot=lambda a,b:sum(x*y for x,y in zip(a,b))
assert all(dot(q,e)==0 for q in quots for e in met+form)
assert [[q[j] for j in qdata['free_coordinates_zero_based']] for q in quots]==[[int(i==j) for j in range(27)] for i in range(27)]
print('All 27 quotient rows kill 71 metric and 147 form sources, with free-coordinate identity.')
ours_words=read('goal-332/root/free.json')
fit=read('goal-412/data/fit.json')
ours=[]
for i,j in enumerate(basis['basis_graph_indices']):
    key=f'G8_{i:03d}'
    assert ours_words[key]==graph_word(cat['graphs'][j])
    assert not fit['rules'][key]['linear']
    ours.append(Q(fit['rules'][key]['origin']))
print('SSG dictionary: 147 exact canonical graph words in common order, all coefficients fixed.')
weights=dict((line.split()[0],Q(line.split()[1].replace('//','/'))) for line in (bg/'weights.txt').read_text().splitlines() if line.strip() and not line.startswith('#'))
assert weights['g080']==weights['t8t8R4']==1
bg_converted=[Q(0)]*147
bg_map=[]
for line in (bg/'g080.txt').read_text().splitlines():
    if not line.strip() or line.startswith('#'): continue
    coef,*factors=line.split()
    coef=Q(coef.replace('//','/'))
    assert len(factors)==8 and all(f.startswith('G:') for f in factors)
    g,s=signed_graph([f[2:] for f in factors])
    bg_map.append({'coefficient':str(coef),'raw_graph_index':g,'sign':s})
    for j,c in basis['graph_coordinates_in_basis'][g].items():
        bg_converted[int(j)] += Q(s)*coef*Q(c)/96
assert len(bg_map)==147
assert len({x['raw_graph_index'] for x in bg_map})==147
print('BG 147 monomials mapped to',len(set(x['raw_graph_index'] for x in bg_map)),'distinct signed raw graphs.')
print('BG monomials on SSG pivot subset:',sum(x['raw_graph_index'] in basis['basis_graph_indices'] for x in bg_map))
print('Raw coordinates differing:',sum(a!=b for a,b in zip(ours,bg_converted)))
qa=[dot(q,ours) for q in quots]
qb=[dot(q,bg_converted) for q in quots]
qd=[a-b for a,b in zip(qa,qb)]
print('Algebraic quotient coordinates differing:',sum(x!=0 for x in qd),'of',len(qd))
print('coordinate | SSG | BG | difference (SSG-BG)')
for j,a,b,d in zip(qdata['free_coordinates_zero_based'],qa,qb,qd): print(j,a,b,d,sep=' | ')
# Convert to approximate decimal only for log readability; exact values retained separately.
print('Q diff approx:',[float(x) for x in qd])
(out/'comparison.json').write_text(json.dumps({'normalization':'BG / 96 = SSG b4 units based on coefficient of t8t8R4','bg_graph_map':bg_map,'basis_raw_indices':basis['basis_graph_indices'],'ssg':[str(x) for x in ours],'bg':[str(x) for x in bg_converted],'q_indices':qdata['free_coordinates_zero_based'],'q_ssg':[str(x) for x in qa],'q_bg':[str(x) for x in qb],'q_diff':[str(x) for x in qd]},indent=2)+'\n')
