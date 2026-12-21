"""Second monomial contraction using explicit all-lower tensors & diagonal metric."""
from pathlib import Path
from itertools import product, permutations
from collections import Counter
from fractions import Fraction as Q
import numpy as np
import json

DATA = Path(__file__).resolve().parent.parent / 'bg' / 'action'
TARGET = Path(__file__).resolve().parent / 'contractions.json'

s = np.ones(11, dtype=np.int64)
s[0] = -1
R = np.zeros((11,) * 4, dtype=np.int64)
for i, j in product(range(11), repeat=2):
    if i != j and (i < 4) == (j < 4):
        w = (-4 if i < 4 else 1) * s[i] * s[j]
        R[i,j,i,j] = w
        R[i,j,j,i] = -w
G = np.zeros((11,) * 4, dtype=np.int64)
for p in permutations(range(4)):
    G[p] = 6 * (-1) ** sum(p[i] > p[j] for i in range(4) for j in range(i+1,4))

def contraction(words):
    if any(k == 'D' for k, _ in words):
        return 0
    external = {k for typ, word in words if typ == 'G' for k in word}
    factors = []
    seen = set()
    for typ, word in words:
        arr = (R if typ == 'R' else G).copy()
        for axis, idx in enumerate(word):
            if idx not in seen:
                shape = [1] * 4
                shape[axis] = 11
                arr *= s.reshape(shape)
                seen.add(idx)
        arr = arr[tuple(slice(0, 4) if idx in external else slice(None) for idx in word)]
        factors.append(arr)
    return int(np.einsum(','.join(word for _, word in words) + '->', *factors, optimize=('greedy', 4**10), dtype=np.int64))

if __name__ == '__main__':
    refs = json.loads(TARGET.read_text())['electric']['raw_contractions']
    for name, expected in refs.items():
        number = 0
        for line in (DATA / (name + '.txt')).read_text().splitlines():
            if line and not line.startswith('#'):
                _, *words = line.split()
                result = contraction([tuple(word.split(':')) for word in words])
                assert expected[number] == result, (name, number, result, expected[number])
                number += 1
        assert number == len(expected)
        print(name, number, 'all equal', flush=True)
