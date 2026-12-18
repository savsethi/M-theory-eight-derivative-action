"""Exact quartic evaluator for Aggarwal et al., arXiv:2506.16391v3.

Sparse Clifford products use Python integers. Tensor evaluations accept diagonal
metrics with entries +/-1. External tensors are ordinary linearized fields.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product

DIM = 11
ETA = (-1,) + (1,) * 10
VOLUME_SIGN = -1  # Gamma^0...Gamma^10 = -1, fixing the irreducible trace.


@lru_cache(None)
def blade_product(left, right):
    sign = 1
    for axis in range(DIM):
        if (left >> axis) & 1:
            sign *= (-1) ** (right & ((1 << axis) - 1)).bit_count()
            if (right >> axis) & 1:
                sign *= ETA[axis]
    return left ^ right, sign


def multiply(left, right):
    result = {}
    for a, x in left.items():
        for b, y in right.items():
            blade, sign = blade_product(a, b)
            result[blade] = result.get(blade, 0) + sign * x * y
    return {blade: value for blade, value in result.items() if value}


def gamma(*axes):
    if len(set(axes)) != len(axes):
        return {}
    result = {0: 1}
    for axis in axes:
        result = multiply(result, {1 << axis: 1})
    return result


def trace(*factors):
    result = {0: 1}
    for factor in factors:
        result = multiply(result, factor)
    return 32 * (result.get(0, 0) + VOLUME_SIGN * result.get((1 << DIM) - 1, 0))


def dot(left, right):
    return sum(sign * x * y for sign, x, y in zip(ETA, left, right))


def flux(momentum, polarization):
    slash_p = {1 << a: ETA[a] * p for a, p in enumerate(momentum) if p}
    return multiply(slash_p, gamma(*polarization))


def flux_amplitude(momenta, polarizations):
    fields = [flux(p, c) for p, c in zip(momenta, polarizations)]
    result = [Q(0), Q(0), Q(0)]
    for i, j, k, l in permutations(range(4)):
        a, b, c, d = [fields[r] for r in (i, j, k, l)]
        weight = dot(momenta[i], momenta[k]) * dot(momenta[j], momenta[l])
        first = sum(ETA[x] * ETA[y] * trace(a, gamma(x), b, gamma(y), c, gamma(x), d, gamma(y)) for x, y in product(range(DIM), repeat=2))
        second = sum(ETA[x] * trace(a, gamma(x), b, c, gamma(x), d) for x in range(DIM))
        third = trace(a, b, c, d)
        for index, value in enumerate((Q(-3, 32) * first, Q(-3, 16) * second, Q(9, 32) * third)):
            result[index] += weight * value
    return result


def riemann(momentum, diagonal):
    """R_abcd = -(1/2) sum_e h_ee (p wedge dx^e)_ab (... )_cd.

    diagonal maps transverse axes to integral h_ee. It is trace free when its
    values sum to zero. p is contravariant and p_flat uses ETA.
    """
    result = {}
    for axis, value in diagonal.items():
        twoform = {}
        for a, p in enumerate(momentum):
            if p and a != axis:
                twoform[a, axis] = ETA[a] * p
                twoform[axis, a] = -ETA[a] * p
        for (a, b), x in twoform.items():
            for (c, d), y in twoform.items():
                key = a, b, c, d
                result[key] = result.get(key, 0) - Q(value * x * y, 2)
    return {key: value for key, value in result.items() if value}


def mixed_amplitude(momenta, gravitons, polarizations):
    """Four functional derivatives of the two mixed traces of eq (79).

    Legs 0,1 are gravitons, legs 2,3 are three-forms. There are 2!*2!
    assignments. All momentum derivatives omit i. There are eight
    derivatives in every term, so the common i**8 equals one.
    """
    curvatures = [riemann(momenta[i], h) for i, h in enumerate(gravitons)]
    fluxes = {i: flux(momenta[i], polarizations[i - 2]) for i in (2, 3)}
    result = [Q(0), Q(0)]
    for i, j in permutations(range(2)):
        for k, l in permutations((2, 3)):
            for (a, b, c, d), r1 in curvatures[i].items():
                for (e, f, g, h), r2 in curvatures[j].items():
                    common = Q(-3, 2) * r1 * r2 * momenta[l][b]
                    result[0] += common * momenta[k][d] * trace(gamma(c), gamma(e, f), fluxes[k], gamma(a), gamma(g, h), fluxes[l])
                    result[1] += common * momenta[k][f] * trace(gamma(e), gamma(c, d), fluxes[k], gamma(a), gamma(g, h), fluxes[l])
    return result


def vector_trace(*matrices):
    import numpy as np
    result = np.eye(DIM, dtype=object)
    for matrix in matrices:
        result = result @ matrix
    return sum(result[i, i] for i in range(DIM))


def t8(matrices):
    a, b, c, d = matrices
    single = sum(vector_trace(a, *tail) for tail in ((b, c, d), (c, b, d), (b, d, c)))
    double = vector_trace(a, b) * vector_trace(c, d) + vector_trace(a, c) * vector_trace(b, d) + vector_trace(a, d) * vector_trace(b, c)
    return 8 * single - 2 * double


def graviton_amplitude(momenta, gravitons):
    import numpy as np
    factors = []
    for p, diagonal in zip(momenta, gravitons):
        leg = []
        for axis, value in diagonal.items():
            matrix = np.zeros((DIM, DIM), dtype=object)
            for a, component in enumerate(p):
                if a != axis:
                    matrix[a, axis] = component
                    matrix[axis, a] = -ETA[axis] * ETA[a] * component
            leg.append((Q(-value, 2), matrix))
        factors.append(leg)
    # t8 is fully symmetric, so all 24 external assignments give one value.
    return 24 * sum(c1 * c2 * c3 * c4 * t8((a, b, c, d)) ** 2 for (c1, a), (c2, b), (c3, c), (c4, d) in product(*factors))
