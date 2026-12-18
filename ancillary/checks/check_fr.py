"""Independent exact BG table contraction on round Freund–Rubin products.
No imports from either action evaluator. Each R is expanded as K*(delta_ac
 delta_bd - delta_ad delta_bc). Lorentz sign follows by counting time slots.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
from math import prod
import json

DATA = Path(__file__).resolve().parent.parent / 'bg' / 'action'


def read_rows(stem):
    for line in (DATA / (stem + '.txt')).read_text().splitlines():
        if line and not line.startswith('#'):
            c, *words = line.split()
            yield Q(c.replace('//', '/')), [tuple(word.split(':')) for word in words]


def parity(xs):
    return (-1) ** sum(a > b for a, b in combinations(xs, 2))


def colour_sum(vertices, neighbours, forms, dimension):
    # A global permutation of the four colours multiplies epsilon products
    # by sign(permutation)**len(forms). Odd components therefore vanish.
    if len(forms) % 2:
        return 0
    assignment = {}

    def visit(used):
        if len(assignment) == len(vertices):
            return prod(parity([assignment[v] for v in form]) for form in forms)
        v = max((v for v in vertices if v not in assignment),
                key=lambda v: (len(neighbours[v] & assignment.keys()), len(neighbours[v]), v))
        forbidden = {assignment[w] for w in neighbours[v] if w in assignment}
        total = 0
        for label in range(min(dimension, used + 1)):
            if label in forbidden:
                continue
            assignment[v] = label
            if label == used:
                total += (dimension - used) * visit(used + 1)
            else:
                total += visit(used)
            del assignment[v]
        return total
    return visit(0)


def contraction(words, KA, KB, flux, electric):
    counts = Counter(letter for _, word in words for letter in word)
    assert set(counts.values()) == {2}
    assert {kind for kind, _ in words} <= {'R', 'G'}
    rwords = [tuple(word) for kind, word in words if kind == 'R']
    gwords = [tuple(word) for kind, word in words if kind == 'G']
    rg_sum = 0
    # Each branch is a product of ordinary Kronecker deltas. Union equal indices.
    for branch in product((0, 1), repeat=len(rwords)):
        parent = {v: v for v in counts}
        def root(v):
            while parent[v] != v:
                v = parent[v]
            return v
        def join(a, b):
            parent[root(a)] = root(b)
        for (a, b, c, d), crossed in zip(rwords, branch):
            join(a, d if crossed else c)
            join(b, c if crossed else d)
        # For each R branch K applies to both distinct first-pair indices,
        # all in the same block. Treat distinctness as valid because equal
        # first-pair indices cancel identically in R before expansion.
        rpairs = [tuple(root(v) for v in word[:2]) for word in rwords]
        forms = [tuple(root(v) for v in word) for word in gwords]
        if any(len(set(xs)) < len(xs) for xs in rpairs + forms):
            continue
        neighbours = {root(v): set() for v in counts}
        for xs in rpairs + forms:
            for a, b in combinations(xs, 2):
                neighbours[a].add(b)
                neighbours[b].add(a)
        remaining = set(neighbours)
        value = (-1) ** sum(branch)
        while remaining:
            active = {min(remaining)}
            while True:
                expanded = active | set().union(*(neighbours[v] for v in active))
                if expanded == active:
                    break
                active = expanded
            remaining -= active
            cr = sum(xs[0] in active for xs in rpairs)
            cg = [xs for xs in forms if xs[0] in active]
            if cg:
                value *= KA ** cr * flux ** len(cg) * colour_sum(active, neighbours, cg, 4)
            else:
                value *= KA ** cr * colour_sum(active, neighbours, [], 4) + KB ** cr * colour_sum(active, neighbours, [], 7)
        rg_sum += value
    # Every time index in R occurs in a signed metric pair; every G has
    # precisely one time index in the electric frame. Net sign is (-1)^(#G/2).
    if electric:
        assert len(gwords) % 2 == 0
        rg_sum *= (-1) ** (len(gwords) // 2)
    return rg_sum


def compute(KA, KB, flux, electric):
    weights = dict((name, Q(w.replace('//', '/'))) for name, w in
                   (line.split() for line in (DATA / 'weights.txt').read_text().splitlines() if line and not line.startswith('#')))
    vals = {}
    details = {}
    for name, weight in weights.items():
        if name.startswith('C_'):
            # Both traces vanish on round products: each curvature two-form
            # is a simple e^a wedge e^b and every cyclic contraction repeats
            # a frame form. Derivative terms also vanish identically.
            vals[name] = Q(0)
            continue
        subtotal = Q(0)
        ds = []
        for c, words in read_rows(name):
            value = 0 if any(k == 'D' for k, _ in words) else contraction(words, KA, KB, flux, electric)
            subtotal += c * value
            ds.append(value)
        vals[name] = subtotal * weight
        details[name] = ds
        print(name, 'monomials', len(ds), 'weighted BG', vals[name], 'b4', vals[name]/96, flush=True)
    print('TOTAL BG', sum(vals.values()), 'b4', sum(vals.values())/96, flush=True)
    return {'case': {'K4': KA,'K7': KB,'flux': flux,'electric': electric},
            'weighted_BG': {k: str(v) for k,v in vals.items()}, 'total_BG': str(sum(vals.values())),
            'total_b4': str(sum(vals.values())/96), 'raw_contractions': details}

if __name__ == '__main__':
    a = compute(-4, 1, 6, True)
    b = compute(4, -1, 6, False)
    out = Path(__file__).resolve().parent / 'contractions.json'
    out.write_text(json.dumps({'electric':a, 'magnetic':b}, indent=2)+'\n')
