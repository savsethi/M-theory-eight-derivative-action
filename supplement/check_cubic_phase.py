#!/usr/bin/env python3
"""Calibrate the the scalar orientation against the leading CJS cubic.

Uses the pinned real Spin(7) Clifford frame. The CJS and Einstein component
calculations and the Grassmann coefficient extraction are separate.
"""
from functools import lru_cache
from itertools import combinations, permutations, product
from pathlib import Path
import sys

import sympy as sp

from check_component import (
    ETA, I, add, bispinor_to_covector, cs_orientation_probe, inner, scale, wedge,
)

from check_five_point import clifford_frame

GAMMA = clifford_frame()
TOP = tuple(range(8))
ANGLE = ((sp.Integer(-1), sp.Integer(1)), (I, I), (1 - I, -1 - I))
SQUARE = (1, -1)
REFERENCE = (1, 1)


def bracket(left, right):
    return left[0] * right[1] - left[1] * right[0]


def two_form(matrix):
    return {(a, b): matrix[a, b] for a, b in combinations(range(8), 2) if matrix[a, b]}


def scalar_wave(a, b, c):
    pieces = []
    for order in permutations((a, b, c)):
        i, j, k = (index - 4 for index in order)
        sign = (-1) ** sum(x > y for x, y in combinations(order, 2))
        pieces.append(scale(wedge(two_form(GAMMA[i]), two_form(GAMMA[j] * GAMMA[k])),
                            sign / sp.sqrt(288)))
    return add(*pieces)


def lower(a, wave):
    return scale(wedge(two_form(GAMMA[a - 4]), wave), 1 / sp.sqrt(2))


def mhv_coefficient(waves):
    def delta(states):
        coefficient = 1
        flavor_order = []
        for flavor in range(8):
            legs = [i for i, state in enumerate(states) if flavor in state]
            if len(legs) != 2:
                return 0
            i, j = legs
            coefficient *= bracket(ANGLE[i], ANGLE[j])
            flavor_order.extend(((i, flavor), (j, flavor)))
        return coefficient * (-1) ** sum(a > b for a, b in combinations(flavor_order, 2))

    value = 0
    for terms in product(*(wave.items() for wave in waves)):
        states, coefficients = zip(*terms)
        value += sp.prod(coefficients) * delta(states)
    denominator = sp.prod(bracket(ANGLE[i], ANGLE[(i + 1) % 3]) ** 2 for i in range(3))
    return sp.simplify(value / denominator)


def einstein_action_cubic(momenta, polarizations):
    # sqrt(-g) has no linear term on the three individually trace-free waves.
    # Compute the coefficient of their product in the Einstein Gamma-Gamma form.
    dimensions = range(4)

    def h(leg, m, n):
        return polarizations[leg].get((m,), 0) * polarizations[leg].get((n,), 0)

    def inverse_linear(leg, m, n):
        return -ETA[m] * ETA[n] * h(leg, m, n)

    def derivative(leg, m, n, a):
        return momenta[leg].get((a,), 0) * h(leg, m, n)

    @lru_cache(None)
    def christoffel_lower(leg, s, m, n):
        return (derivative(leg, s, m, n) + derivative(leg, s, n, m)
                - derivative(leg, m, n, s)) / 2

    @lru_cache(None)
    def gamma_linear(leg, r, m, n):
        return ETA[r] * christoffel_lower(leg, r, m, n)

    @lru_cache(None)
    def gamma_quadratic(i, j, r, m, n):
        return sum(inverse_linear(i, r, s) * christoffel_lower(j, s, m, n)
                   for s in dimensions)

    def gamma_square(left, right, m, n, r, s):
        return left(r, m, s) * right(s, n, r) - left(r, m, n) * right(s, r, s)

    result = 0
    for i, j, k in permutations(range(3)):
        for m, n, r, s in product(dimensions, repeat=4):
            metric = ETA[m] if m == n else 0
            left = lambda r, m, n: gamma_linear(j, r, m, n)
            right = lambda r, m, n: gamma_linear(k, r, m, n)
            result += inverse_linear(i, m, n) * gamma_square(left, right, m, n, r, s)
            left = lambda r, m, n: gamma_linear(i, r, m, n)
            right = lambda r, m, n: gamma_quadratic(j, k, r, m, n)
            result += metric * (gamma_square(left, right, m, n, r, s)
                                + gamma_square(right, left, m, n, r, s))

    # 4 kappa from (2 kappa)^3/(2 kappa^2), and -1 from the two Fourier derivatives.
    return sp.simplify(-4 * result)


def main():
    momenta = [bispinor_to_covector(left, SQUARE) for left in ANGLE]
    assert momenta[0] == {(0,): 1, (1,): 1}
    assert momenta[1] == {(2,): 1, (3,): I}
    assert add(*momenta) == {}

    def negative_vector(leg):
        return scale(bispinor_to_covector(ANGLE[leg], REFERENCE),
                     sp.sqrt(2) / bracket(SQUARE, REFERENCE))

    plus = scale(bispinor_to_covector(ANGLE[0], SQUARE),
                 sp.sqrt(2) / bracket(ANGLE[0], ANGLE[2]))
    einstein_polarizations = [negative_vector(0), negative_vector(1), plus]
    for momentum, vector in zip(momenta, einstein_polarizations):
        assert sp.simplify(inner(momentum, vector)) == 0
        assert sp.simplify(inner(vector, vector)) == 0

    # J_a e_+ = e_a, J_a e_a = -e_-. Its fourth power on h_+ is 6 h_-.
    # The real Clifford convention has Pfaffian -1, fixing the top-wave sign.
    for index in range(4, 11):
        wave = {(): 1}
        for _ in range(4):
            wave = lower(index, wave)
        assert wave == {TOP: -6}

    q1 = {(0,): -sp.Rational(1, 2), (1,): sp.Rational(1, 2)}
    q2 = {(2,): sp.Rational(1, 2), (3,): -I / 2}
    v2_factor = -I / sp.sqrt(2)
    v3_factor = I / sp.sqrt(2)
    assert add(q1, scale(negative_vector(1), -v2_factor)) == {}
    assert add(q1, scale(q2, -1), scale(negative_vector(2), -v3_factor)) == {}

    scalar = scalar_wave(8, 9, 10)
    # J_8 C_(ab8) = -C_(ab-), for each ascending pair below.
    vector_45 = scale(lower(8, scalar_wave(4, 5, 8)), -1)
    vector_67 = scale(lower(8, scalar_wave(6, 7, 8)), -1)
    for wave in (scalar, vector_45, vector_67):
        assert sp.simplify(sum(value ** 2 for value in wave.values())) == 1
    assert wedge(scalar, scalar) == {TOP: 1}

    ward_gravitons = mhv_coefficient([{TOP: -1}, {TOP: -1}, {(): 1}])
    action_gravitons = einstein_action_cubic(momenta, einstein_polarizations)
    assert ward_gravitons == action_gravitons == -4

    ward_forms = mhv_coefficient([scalar, scale(vector_45, v2_factor),
                                  scale(vector_67, v3_factor)])
    # sqrt(2) kappa from (sqrt(2) kappa)^3/(2 kappa^2), and -1 from d -> i p.
    action_forms = -sp.sqrt(2) * cs_orientation_probe()
    assert ward_forms == -sp.sqrt(2)
    assert action_forms == I * sp.sqrt(2)
    assert I ** 3 * ward_forms == action_forms
    assert (-I) ** 3 * ward_forms == -action_forms
    print(f"Einstein cubic (Ward and action), per kappa: {action_gravitons}")
    print(f"Three-form cubic (before phase, Ward), per kappa: {ward_forms}")
    print(f"Three-form cubic (CJS), per kappa: {action_forms}")
    print("The common form phase +i matches the cubic in this real Clifford convention.")


if __name__ == "__main__":
    main()
