#!/usr/bin/env python3
"""Mixed five-point component on the exact B2X8 circle fixture."""
from collections import defaultdict
from itertools import combinations, permutations, product
from functools import lru_cache

import sympy as sp

from check_five_point import bracket, clifford_frame, spin_seven_volume_form


def wedge(left, right):
    result = defaultdict(int)
    for a, x in left.items():
        for b, y in right.items():
            glued = a + b
            if len(set(glued)) == len(glued):
                sign = (-1)**sum(i > j for i, j in product(a, b))
                result[tuple(sorted(glued))] += sign * x * y
    return {k: v for k, v in result.items() if v}


def covariant_fock_waves():
    g = clifford_frame()

    def two_form(matrix):
        return {(a, b): int(matrix[a, b]) for a, b in combinations(range(8), 2)
                if matrix[a, b]}

    omega = [two_form(matrix) for matrix in g]
    metrics = [wedge(omega[i], omega[4]) for i in range(4)]
    form = defaultdict(int)
    for p in permutations((4, 5, 6)):
        sign = (-1)**sum(i > j for i, j in combinations(p, 2))
        for subset, value in wedge(omega[p[0]], two_form(g[p[1]] * g[p[2]])).items():
            form[subset] += sign * value
    three_form = {k: v for k, v in form.items() if v}
    cycle = [wedge(omega[i], omega[(i+1)%5]) for i in range(5)]
    return [*metrics, three_form], cycle, [wedge(o,o) for o in omega]


def spinors_for_momentum(momentum):
    p0, p1, p2, p3 = momentum
    p = sp.Matrix([[p0 + p3, p1 - sp.I*p2], [p1 + sp.I*p2, p0 - p3]])
    for i in range(2):
        for j in range(2):
            if p[i, j]:
                left = p[:, j]
                right = p[i, :].T / p[i, j]
                assert (left * right.T - p).applyfunc(sp.simplify) == sp.zeros(2)
                return left, right
    raise ValueError("zero momentum")


def middle_coefficient(left, right, waves, cayley):
    angle = {(i, j): bracket(left[i], left[j]) for i, j in combinations(range(5), 2)}
    square = lambda i, j: bracket(right[i], right[j])
    xi = [0, 0, square(3, 4) / square(2, 3), square(4, 2) / square(2, 3), 1]

    @lru_cache
    def minor(legs):
        if len(legs) == 2:
            return angle[legs]
        i, j, k = legs
        return sp.expand(angle[i, j]*xi[k] - angle[i, k]*xi[j] + angle[j, k]*xi[i])

    contributions = []
    for terms in product(*(wave.items() for wave in waves)):
        occupied, prefactors = zip(*terms)
        rows = [tuple(i for i in range(5) if a in occupied[i]) for a in range(8)]
        if any(len(row) not in (2, 3) for row in rows):
            continue
        extra = tuple(a for a, row in enumerate(rows) if len(row) == 3)
        if extra not in cayley:
            continue
        flavor_first = [(i, a) for a, row in enumerate(rows) for i in row]
        sign = (-1)**sum(x > y for x, y in combinations(flavor_first, 2))
        term = sign * cayley[extra] * sp.prod(prefactors)
        term *= sp.prod(minor(row) for row in rows)
        contributions.append(term)
    return sp.expand(sum(contributions)), angle[0, 1], square(2, 3)


def t8_four_graviton():
    momenta = [(2, 2, 0, 0), (2, -2, 0, 0), (-2, 0, -2, 0), (-2, 0, 2, 0)]
    left, right = zip(*(spinors_for_momentum(p) for p in momenta))
    assert sum((v*w.T for v, w in zip(left, right)), sp.zeros(2)).applyfunc(sp.simplify) == sp.zeros(2)
    eta = sp.diag(-1, 1, 1, 1)
    ref = sp.Matrix([1, 2])

    def vector(p):
        return sp.Matrix([(p[0,0] + p[1,1])/2, (p[0,1] + p[1,0])/2,
                          (p[1,0] - p[0,1])/(2*sp.I), (p[0,0] - p[1,1])/2])

    matrices = []
    for i, p in enumerate(momenta):
        if i < 2:
            e = vector(sp.sqrt(2) * left[i] * ref.T / bracket(right[i], ref))
        else:
            e = vector(sp.sqrt(2) * ref * right[i].T / bracket(ref, left[i]))
        p = sp.Matrix(p)
        assert sp.simplify((e.T*eta*e)[0]) == sp.simplify((p.T*eta*e)[0]) == 0
        matrices.append(eta*(p*e.T - e*p.T))
    a,b,c,d = matrices
    traces4 = [sp.trace(a*b*c*d), sp.trace(a*c*b*d), sp.trace(a*c*d*b)]
    traces2 = [sp.trace(a*b)*sp.trace(c*d), sp.trace(a*c)*sp.trace(b*d),
               sp.trace(a*d)*sp.trace(b*c)]
    t8 = sp.simplify(8*sum(traces4) - 2*sum(traces2))
    # Four geometric R_i=(p_i wedge e_i)^2/2, 24 assignments,
    # with an additional sqrt(2) per wave for action-kinetic unit norm.
    amplitude = sp.Rational(24, 4)*t8**2
    basis = bracket(left[0], left[1])**4*bracket(right[2], right[3])**4
    return sp.simplify(amplitude / basis)
