"""Exact pure-spinor probes of the leading eleven-dimensional anomaly source.

Complexified Euclidean Clifford convention is used solely to evaluate a
signature-independent polynomial identity. No superspace primitive is inferred.
"""
from itertools import combinations
import json
import sympy as sp


def gamma(index, spinor):
    result = {}
    for state, coefficient in spinor.items():
        if index == 10:
            target = state
            factor = (-1) ** state.bit_count()
        else:
            bit = index // 2
            target = state ^ (1 << bit)
            factor = (-1) ** ((state & ((1 << bit) - 1)).bit_count())
            if index % 2:
                factor *= sp.I * (-1) ** ((state >> bit) & 1)
        result[target] = sp.expand(coefficient * factor)
    return result


def clifford(indices, spinor):
    for index in reversed(indices):
        spinor = gamma(index, spinor)
    return spinor


def bilinear(indices, spinor):
    image = clifford(indices, spinor)
    image = clifford((1, 3, 5, 7, 9), image)
    return sp.expand(sum(value * image.get(state, 0) for state, value in spinor.items()))


def permutation_sign(indices):
    return (-1) ** sum(a > b for position, a in enumerate(indices) for b in indices[position + 1:])


def curvature(spinor, values, six_coefficient=1):
    two_bilinears = {pair: bilinear(pair, spinor) for pair in combinations(range(11), 2)}
    two_bilinears = {pair: value for pair, value in two_bilinears.items() if value != 0}
    six_bilinears = {subset: bilinear(subset, spinor) for subset in combinations(range(11), 6)}
    six_bilinears = {subset: value for subset, value in six_bilinears.items() if value != 0}
    result = sp.zeros(11)
    for a, b in combinations(range(11), 2):
        value = 0
        for (g, h), coefficient in two_bilinears.items():
            indices = (g, h, a, b)
            if len(set(indices)) == 4:
                value += 2 * coefficient * permutation_sign(indices) * values[tuple(sorted(indices))]
        for subset, field in values.items():
            indices = (a, b) + subset
            if len(set(indices)) == 6:
                coefficient = six_bilinears.get(tuple(sorted(indices)), 0)
                value += six_coefficient * permutation_sign(indices) * coefficient * field
        result[a, b] = sp.expand(value)
        result[b, a] = -result[a, b]
    return result, len(two_bilinears), len(six_bilinears)


def anomaly(matrix):
    square = matrix * matrix
    trace2 = sp.trace(square)
    trace4 = sp.trace(square * square)
    return sp.expand(trace4), sp.expand(trace2**2)


def run():
    spinor = {0: sp.Integer(1), 7: sp.Integer(1)}
    # Check Clifford anticommutators on the complete basis.
    for state in range(32):
        basis = {state: sp.Integer(1)}
        for a in range(11):
            assert gamma(a, gamma(a, basis)) == basis
        for a, b in combinations(range(11), 2):
            first, second = gamma(a, gamma(b, basis)), gamma(b, gamma(a, basis))
            assert all(sp.expand(first.get(s, 0) + second.get(s, 0)) == 0 for s in first.keys() | second.keys())
    assert all(bilinear((a,), spinor) == 0 for a in range(11))
    charge = sp.zeros(32)
    for column in range(32):
        for row, value in clifford((1, 3, 5, 7, 9), {column: sp.Integer(1)}).items():
            charge[row, column] = value
    assert charge.T == -charge
    for index in range(11):
        lowered_gamma = sp.zeros(32)
        for column in range(32):
            for row, value in clifford((1, 3, 5, 7, 9), gamma(index, {column: sp.Integer(1)})).items():
                lowered_gamma[row, column] = value
        assert lowered_gamma.T == lowered_gamma
    assert any(bilinear(pair, spinor) != 0 for pair in combinations(range(11), 2))
    fields = {subset: sp.Symbol('g' + '_'.join(map(str, subset))) for subset in combinations(range(11), 4)}
    matrix, number_two, number_six = curvature(spinor, fields)
    # Compute the complete image of the 330-dimensional flux map first.
    # Expanding in the original 330 named coordinates produces unnecessary
    # expressions. The 29 pivot columns span precisely the same matrix image.
    flux_map, _ = sp.linear_eq_to_matrix(
        [matrix[a, b] for a, b in combinations(range(11), 2)], list(fields.values()))
    _, pivots = flux_map.rref()
    assert len(pivots) == 29
    coordinates = sp.symbols('t:' + str(len(pivots)))
    image_matrix = sp.zeros(11)
    for row, (a, b) in enumerate(combinations(range(11), 2)):
        image_matrix[a, b] = sum(flux_map[row, column] * coordinate
                                 for column, coordinate in zip(pivots, coordinates))
        image_matrix[b, a] = -image_matrix[a, b]
    trace4, trace2_squared = anomaly(image_matrix)
    residual = sp.expand(4 * trace4 - trace2_squared)
    assert residual == 0
    assert trace4 != 0
    # Changing the anomaly ratio gives a nonzero quartic at this pure spinor.
    assert sp.expand(4 * trace4 + trace2_squared) != 0
    # Compute both the Spin(11) orbit tangent and the quadratic-cone tangent.
    orbit = sp.zeros(32, 56)
    for column, pair in enumerate(combinations(range(11), 2)):
        for state, coefficient in clifford(pair, spinor).items():
            orbit[state, column] = coefficient
    for state, coefficient in spinor.items():
        orbit[state, 55] = coefficient
    jacobian = sp.zeros(11, 32)
    for a in range(11):
        for column in range(32):
            image = clifford((1, 3, 5, 7, 9), gamma(a, {column: sp.Integer(1)}))
            jacobian[a, column] = 2 * sum(value * image.get(state, 0)
                                         for state, value in spinor.items())
    assert jacobian.rank() == 9
    assert orbit[:, :55].rank() == 23
    assert orbit.rank() == 23
    assert jacobian * orbit == sp.zeros(11, 56)
    # A malformed relative gamma-six coefficient fails at an exact flux fixture.
    fixture = {subset: sp.Integer((31 * index + index**2) % 17 - 8)
               for index, subset in enumerate(combinations(range(11), 4))}
    wrong_matrix, _, _ = curvature(spinor, fixture, six_coefficient=2)
    wrong_trace4, wrong_trace2_squared = anomaly(wrong_matrix)
    assert sp.expand(4 * wrong_trace4 - wrong_trace2_squared) != 0
    # Independent exact rational Spin rotations probe a less sparse spinor.
    rotated = dict(spinor)
    for pair in [(0, 6), (3, 10), (2, 9)]:
        image = clifford(pair, rotated)
        rotated = {state: sp.expand(sp.Rational(3, 5) * rotated.get(state, 0)
                                   + sp.Rational(4, 5) * image.get(state, 0))
                   for state in rotated.keys() | image.keys()}
    assert len(rotated) == 16
    assert all(bilinear((a,), rotated) == 0 for a in range(11))
    second_fixture = {subset: sp.Integer((37 * index + index**2) % 23 - 11)
                      for index, subset in enumerate(combinations(range(11), 4))}
    rotated_matrix, _, _ = curvature(rotated, second_fixture)
    rotated_trace4, rotated_trace2_squared = anomaly(rotated_matrix)
    assert rotated_trace4 != 0
    assert sp.expand(4 * rotated_trace4 - rotated_trace2_squared) == 0
    terms = len(sp.Add.make_args(trace4))
    return {"Clifford_basis_checks": True, "pure_spinor_vector_constraints": [0] * 11,
            "two_form_bilinears_nonzero": number_two, "six_form_bilinears_nonzero": number_six,
            "arbitrary_four_form_components": len(fields), "trace4_monomials": terms,
            "flux_map_rank": len(pivots), "flux_pivot_columns": list(pivots),
            "Spin11_orbit_tangent_rank": 23, "pure_cone_Jacobian_rank": 9,
            "four_trace4_minus_trace2_squared": 0,
            "reversed_anomaly_ratio_detected": True,
            "wrong_gamma_six_coefficient_detected": True,
            "rational_Spin_rotation_fixture": True,
            "scope": "open orbit polynomial certificate; prime-ideal input in companion proof"}


if __name__ == '__main__':
    print(json.dumps(run(), indent=2))
