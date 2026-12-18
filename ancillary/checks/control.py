"""Independently contract SSG and BG original words with sparse Gaussian integer flux."""
import json, subprocess, tempfile
from fractions import Fraction as Q
from pathlib import Path
here=Path(__file__).resolve().parent
ssg=here.parent/'local'
bg=here.parent/'bg/action'
words=json.loads((ssg/'goal-332/root/free.json').read_text())
fit=json.loads((ssg/'goal-412/data/fit.json').read_text())['rules']
ssgwords=[words[f'G8_{i:03d}'] for i in range(147)]
ssgcoefs=[Q(fit[f'G8_{i:03d}']['origin']) for i in range(147)]
bgwords=[]; bgcoefs=[]
for line in (bg/'g080.txt').read_text().splitlines():
    if not line.strip() or line.startswith('#'): continue
    c,*f=line.split()
    bgcoefs.append(Q(c.replace('//','/'))/96)
    bgwords.append([x[2:] for x in f])
# separate direct trace witness, tr_(Lambda^2) T_G^8 = raw trace / 2^8
trace=['abcd','cdef','efgh','ghij','ijkl','klmn','mnop','opab']
data='\n'.join(' '.join(w) for w in ssgwords+bgwords+[trace])+'\n'
with tempfile.TemporaryDirectory(dir=here) as d:
    exe=Path(d)/'fixture'
    subprocess.run(['c++','-std=c++17','-O3',str(here/'fixture.cpp'),'-o',str(exe)],check=True)
    for fixture in ('nonnull','null'):
        result=subprocess.check_output([str(exe),fixture],input=data,text=True)
        values=[tuple(map(int,l.split())) for l in result.splitlines()]
        assert len(values)==295
        assert values[0]==((48**4 if fixture=='nonnull' else 0),0)
        def weighted(coefs,values): return [sum(c*v[i] for c,v in zip(coefs,values)) for i in range(2)]
        a=weighted(ssgcoefs,values[:147]); b=weighted(bgcoefs,values[147:294])
        print(f'{fixture} SSG (b4 units):',list(map(str,a)))
        print(f'{fixture} BG (b4 units):',list(map(str,b)))
        print(f'{fixture} difference (b4 units):',list(map(str,[x-y for x,y in zip(a,b)])))
        print(f'{fixture} tr(T^8):',[str(Q(v,256)) for v in values[-1]])
        if fixture=='null':
            assert values[-1]==(80*256,0)
            assert a==b
        # Compare direct contraction of each BG monomial against canonical mapping.
        m=json.loads((here/'comparison.json').read_text())['bg_graph_map']
        basis=json.loads((ssg/'goal-024/flux_basis.json').read_text())
        for val,info in zip(values[147:294],m):
            raw=basis['graph_coordinates_in_basis'][info['raw_graph_index']]
            rec=weighted([Q(c)*info['sign'] for c in raw.values()],[values[int(j)] for j in raw])
            assert list(val)==rec
        print('All 147 BG original words separately agree with signed finite-dimensional reduction.')
