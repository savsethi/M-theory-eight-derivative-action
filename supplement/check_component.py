from itertools import combinations
from math import prod

import sympy as sp

I = sp.I
ETA = (-1, *([1] * 10))
BLADE = (8, 9, 10)


def inner(left, right):
    return sp.expand(sum(value * right.get(ids, 0) * prod(ETA[i] for i in ids)
                         for ids, value in left.items()))


def covector(vector):
    return {(i,): ETA[i] * entry for i, entry in enumerate(vector) if entry}


def wedge(left, right):
    result = {}
    for a, x in left.items():
        for b, y in right.items():
            if set(a).isdisjoint(b):
                indices = tuple(sorted(a + b))
                sign = (-1) ** sum(i > j for i in a for j in b)
                result[indices] = result.get(indices, 0) + sign * x * y
    return {indices: sp.expand(value) for indices, value in result.items()}


def interior(index, form):
    return {tuple(i for i in ids if i != index): (-1) ** ids.index(index) * value
            for ids, value in form.items() if index in ids}


def bispinor_to_covector(left, right):
    a, b, c, d = [x * y for x in left for y in right]
    return covector(((a + d) / 2, (b + c) / 2, (c - b) / (2 * I), (a - d) / 2))


def add(*forms):
    return {ids: value for ids in set().union(*forms)
            if (value := sp.expand(sum(form.get(ids, 0) for form in forms))) != 0}


def scale(form, factor):
    return {ids: value * factor for ids, value in form.items()}


def minus_square(momentum):
    return -inner(momentum, momentum)


def cs_orientation_probe():
    # A nonzero cubic Chern-Simons component with the same scalar blade.
    # The Fourier convention here is d -> p, with no derivative i.
    p1 = {(0,): 1, (1,): 1}
    p2 = {(2,): 1, (3,): I}
    p3 = scale(add(p1, p2), -1)
    q1 = {(0,): -sp.Rational(1, 2), (1,): sp.Rational(1, 2)}
    q2 = {(2,): sp.Rational(1, 2), (3,): -I/2}
    polarizations = [
        {BLADE: 1},
        wedge(q1, {(4, 5): 1}),
        wedge(add(q1, scale(q2, -1)), {(6, 7): 1}),
    ]
    momenta = [p1, p2, p3]
    for momentum, wave in zip(momenta, polarizations):
        assert minus_square(momentum) == 0
        contractions = [scale(interior(i, wave), ETA[i] * value) for (i,), value in momentum.items()]
        assert not add(*contractions)
        assert any(wedge(momentum, wave).values())

    strengths = [wedge(momentum, wave) for momentum, wave in zip(momenta, polarizations)]
    orderings = ((0, 1, 2), (1, 2, 0), (2, 0, 1))
    top = tuple(range(11))
    terms = [wedge(polarizations[a], wedge(strengths[b], strengths[c]))[top]
             for a, b, c in orderings]
    assert terms == [I, I, I]
    coupling = -sum(terms) / 3
    assert coupling == -I
    odd_flip = -coupling
    assert odd_flip != coupling

    # Fixing a single vector polarization to be longitudinal annihilates
    # the entire functional after two differentiated permutations vanish.
    gauge_wave = wedge(p2, {(4, 5): 1})
    assert not any(wedge(gauge_wave, wedge(strengths[2], strengths[0])).values())
    return coupling
