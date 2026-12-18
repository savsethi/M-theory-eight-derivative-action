"""Verify stored kinematics and sums, without recomputing exchange diagrams."""
import hashlib
import json
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

def read(name):
    return json.loads(Path(__file__).with_name(name + '.json').read_text())

def dot(a, b):
    return sum((-1 if i in (0, 2) else 1) * x * y
               for i, (x, y) in enumerate(zip(a, b, strict=True)))

p = 1000033
inputs, results, manifest = map(read, ('input', 'results', 'manifest'))
assert inputs.keys() == results.keys() == manifest.keys()
assert len(inputs) == 16
assert [a[0] - b[0] for a,b in zip(inputs['fresh']['square'], inputs['s10']['square'])] == [5,-10,5,0,0,0,0,0]
for name, data in inputs.items():
    row = results[name]
    ref = manifest[name]
    digest = hashlib.sha256(json.dumps(data, sort_keys=True).encode()).hexdigest()
    assert digest == ref['sha256'] == row['hash']
    momenta = []
    for wave in data['waves']:
        q, *blades = [list(map(Q, v)) for v in wave]
        assert dot(q,q) == 0 and all(dot(q,v)==0 for v in blades)
        momenta.append(q)
    assert len(momenta) == 8 and not any(map(sum,zip(*momenta)))
    channels = {}
    for n in (2,3,4):
        for subset in combinations(range(8),n):
            if n == 4 and 0 not in subset:
                continue
            v = list(map(sum,zip(*(momenta[i] for i in subset))))
            channels[''.join(map(str,subset))] = str(dot(v,v))
    assert len(channels) == 119 and '0' not in channels.values()
    assert channels == ref['channels']
    total = sum(map(Q,row['BG_parts'].values()))
    assert total == Q(row['BG'])
    if name not in ('W0','W1'):
        w = row['ward']
        assert sum(Q(w[k]) for k in ('singlet','Hessian','local')) == Q(w['total']) == total
    s = row['SSG_mod']
    assert (s['lower'] + s['Mu'] + s['Xd']) % p == s['parent']
    assert total.numerator * pow(total.denominator, -1, p) % p == s['parent']
assert results['fresh']['SSG_mod']['parent'] == 954275
print('16 kinematic and modular checks, 14 exact Ward sums, fresh residue 954275')
