"""Check stream integrity and the exact final reduction in the companion note."""
from collections import Counter
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path

here = Path(__file__).resolve().parent
for entry in (here / 'SHA256SUMS').read_text().splitlines():
    digest, name = entry.split()
    assert hashlib.sha256((here / name).read_bytes()).hexdigest() == digest
counts = Counter()
with (here / 'field-redefinitions.jsonl').open() as source:
    for line in source:
        letter, n, block, label, q, words, free = json.loads(line)
        assert len(free) == {'J':2, 'U':3, 'j':1}[letter]
        assert n == sum(w[0]!='E' for w in words)
        assert Q(q).denominator > 0
        counts[letter] += 1
assert counts == {'J':8921, 'U':10469, 'j':10329}
basis = here.parent / 'verification/local/goal-024/flux_basis.json'
b = json.loads(basis.read_text())
a = json.loads((here / 'octic.json').read_text())
t = b['graph_coordinates_in_basis']
assert a['names'] == ['direct','stress','CS']
for raw, reduced in zip(a['words'], a['coordinates'], strict=True):
    result = [Q(0)] * 147
    for x, row in zip(raw, t, strict=True):
        for j, y in row.items():
            result[int(j)] += Q(x)*Q(y)
    assert result == list(map(Q,reduced))
def sums(key):
    return [sum(map(Q,column)) for column in zip(*a[key],strict=True)]
raw = sums('words')
assert len(raw)==191 and all(raw)
assert {str(i):str(v) for i,v in enumerate(raw) if i not in b['basis_graph_indices']} == a['relations']
assert sums('coordinates') == [0]*147
assert sums('quotient') == [0]*27
print(dict(counts), '191 raw nonzero coefficients, 147 exact zeros after reduction')
