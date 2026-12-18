"""Offline exact evaluator for six grouped eleven-dimensional densities."""
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import factorial, prod
import json
from pathlib import Path

FORMULAS = json.loads(Path(__file__).with_name('definitions.json').read_text())
METRIC = tuple(FORMULAS['conventions']['signature'])
AXES = tuple(range(len(METRIC)))
ETA = {(i, i): METRIC[i] for i in AXES}


def coefficient(group, key):
    return Fraction(FORMULAS[group][key])


def clean(tensor):
    return {key: value for key, value in tensor.items() if value}


def sign(indices):
    return (-1) ** sum(a > b for a, b in combinations(indices, 2))


def metric_product(indices):
    return prod(METRIC[i] for i in indices)


@cache
def merge(a, b):
    if set(a).intersection(b):
        return (), 0
    return tuple(sorted(a + b)), sign(a + b)


def wedge(left, right):
    out = defaultdict(int)
    for a, x in left.items():
        for b, y in right.items():
            blade, parity = merge(a, b)
            if parity:
                out[blade] += parity * x * y
    return clean(out)


def dual(form):
    # Standard Hodge star in the oriented mostly-plus frame.
    out = {}
    for a, x in form.items():
        b = tuple(i for i in AXES if i not in a)
        out[b] = sign(a + b) * metric_product(a) * x
    return clean(out)


def pair(left, right):
    return sum(metric_product(k) * x * right.get(k, 0) for k, x in left.items())


def slots(form):
    """Residual blade -> vector of contractions by individual frame vectors."""
    out = defaultdict(dict)
    for blade, x in form.items():
        for index, slot in enumerate(blade):
            out[blade[:index] + blade[index + 1:]][slot] = (-1)**index * x
    return out


def stress(left, right):
    a, b = slots(left), slots(right)
    out = defaultdict(int)
    for k in a.keys() & b.keys():
        weight = metric_product(k)
        for i, x in a[k].items():
            for j, y in b[k].items():
                out[i, j] += weight * x * y
                out[j, i] += weight * x * y
    trace = pair(left, right)
    for i in AXES:
        out[i, i] -= METRIC[i] * trace
    return clean(out)


def form_contraction(form, three_form):
    out = defaultdict(int)
    for k, entries in slots(form).items():
        if k in three_form:
            w = metric_product(k) * three_form[k]
            for i, x in entries.items():
                out[i,] += w * x
    return clean(out)


def endomorphism(form):
    """Raise the first index of an antisymmetric covariant matrix."""
    return {(a, b): v for (i, j), x in form.items()
            for a, b, v in ((i, j, METRIC[i]*x), (j, i, -METRIC[j]*x))}


def matrix_product(left, right):
    rows = defaultdict(list)
    for (j, k), y in right.items():
        rows[j].append((k, y))
    out = defaultdict(int)
    for (i, j), x in left.items():
        for k, y in rows[j]:
            out[i, k] += x * y
    return clean(out)


def trace(matrix):
    return sum(value for (i, j), value in matrix.items() if i == j)


def trace_product(left, right):
    return sum(x * right.get((j, i), 0) for (i, j), x in left.items())


def symmetry_multiplicity(indices):
    return factorial(len(indices)) // prod(factorial(indices.count(i)) for i in set(indices))


def geometry_values(R, potential):
    # Decompose R into canonical left two-form blades and their right two-forms.
    right_forms = defaultdict(dict)
    for (a, b, c, d), x in R.items():
        if a < b and c < d:
            right_forms[a, b][c, d] = x
    blades = sorted(right_forms)
    left = [{blade: 1} for blade in blades]
    right = [right_forms[blade] for blade in blades]
    matrices = [[endomorphism(form) for form in forms] for forms in (left, right)]

    @cache
    def mat_pair(side, i, j):
        return matrix_product(matrices[side][i], matrices[side][j])

    @cache
    def trace_pair(side, i, j):
        return trace(mat_pair(side, i, j))

    def traces(side, labels):
        i, j, k, l = labels
        single = sum(trace_product(mat_pair(side, i, a), mat_pair(side, b, c))
                     for a,b,c in ((j,k,l), (k,j,l), (k,l,j)))
        double = sum(trace_pair(side, i, a) * trace_pair(side, b, c)
                     for a,b,c in ((j,k,l), (k,j,l), (l,j,k)))
        return single, double

    @cache
    def right_wedge(i, j):
        return wedge(right[i], right[j])

    def right_wedge_coefficient(labels, target):
        # Only the indicated target 8-blade is needed, not an entire 8-form.
        i, j, k, l = labels
        first, last = right_wedge(i, j), right_wedge(k, l)
        answer = 0
        for u in combinations(target, 4):
            x = first.get(u, 0)
            if x:
                v = tuple(a for a in target if a not in u)
                answer += sign(u + v) * x * last.get(v, 0)
        return answer

    weight_single = coefficient('geometry_000', 't8_single_trace_weight')
    weight_double = coefficient('geometry_000', 't8_double_trace_weight')
    weight_lovelock = coefficient('geometry_001', 'L4_wedge_pair_weight')
    tt = lovelock = anomaly_single = anomaly_double = 0
    potential_complements = [(tuple(a for a in AXES if a not in p), x*sign(p + tuple(a for a in AXES if a not in p)))
                             for p, x in potential.items()]
    for labels in combinations_with_replacement(range(len(blades)), 4):
        active = tuple(a for i in labels for a in blades[i])
        unique = set(active)
        copies = symmetry_multiplicity(labels)
        # All eight distinct left indices give the exterior contraction only.
        if len(unique) == 8:
            u = tuple(sorted(active))
            lovelock += weight_lovelock * copies * metric_product(u) * sign(active) * right_wedge_coefficient(labels, u)
            continue
        # Every closed matrix trace has even incident degree at every left index.
        if any(active.count(a) % 2 for a in unique):
            continue
        t, d = traces(0, labels)
        left_t8 = weight_single*t + weight_double*d
        if left_t8:
            u, v = traces(1, labels)
            tt += copies*left_t8*(weight_single*u + weight_double*v)
        # For even exterior factors, symmetrize four matrices over the
        # three cyclic/reversal classes, which have equal multiplicity.
        if (t or d) and potential_complements:
            x = sum(v*right_wedge_coefficient(labels, u) for u, v in potential_complements)
            anomaly_single += copies*Fraction(t, 3)*x
            anomaly_double += copies*Fraction(d, 3)*x
    return (coefficient('geometry_000', 'overall_weight') * tt,
            coefficient('geometry_001', 'overall_weight') * lovelock,
            coefficient('geometry_002', 'overall_weight') * anomaly_single,
            coefficient('geometry_003', 'overall_weight') * anomaly_double)


def odd_geometry_value(R, jet):
    undifferentiated = jet.get((), {})

    @cache
    def stress_term(left, right, m):
        if not undifferentiated or left not in jet or right not in jet:
            return {}
        J = dual(wedge(jet[left], jet[right]))
        return stress(undifferentiated, wedge({(m,): 1}, J))

    @cache
    def contraction_term(a, c, b):
        if any((i,) not in jet for i in (a, c, b)):
            return {}
        J = dual(wedge(jet[a,], jet[c,]))
        return form_contraction(jet[b,], J)

    stress_weight = coefficient('quartic_000', 'stress_weight')
    contraction_weight = coefficient('quartic_000', 'contraction_weight')
    out = 0
    for (a, b, c, d), x in R.items():
        stress_part = sum(stress_term(left, right, m).get((b, d), 0)
                          for m in AXES for left,right in (((a, m),(c,)), ((a,), (c,m))))
        contraction_part = contraction_term(a, c, b).get((d,), 0)
        out += x*metric_product((a,b,c,d))*(stress_weight*stress_part + contraction_weight*contraction_part)
    return out


def quartic_value(jet):
    stress_weight = coefficient('quartic_001', 'stress_pair_weight')
    trace_weight = coefficient('quartic_001', 'trace_pair_weight')
    wedge_weight = coefficient('quartic_001', 'wedge_pair_weight')

    @cache
    def b4(words):
        if any(w not in jet for w in words):
            return 0
        a, b, c, d = (jet[w] for w in words)
        x, y = stress(a, b), stress(c, d)
        return (stress_weight * pair(x, y) + trace_weight*pair(x, ETA)*pair(y, ETA)
                + wedge_weight*pair(wedge(a, b), wedge(c, d)))

    out = 0
    for a,b in product(AXES, repeat=2):
        for assignments in product((0,2), (0,2), (0,3), (0,3)):
            words = [()]*4
            for target, m in zip(assignments, (a,a,b,b)):
                words[target] += (m,)
            out += METRIC[a]*METRIC[b]*b4(tuple(words))
    return coefficient('quartic_001', 'overall_weight') * out


def grouped(R, jet, C):
    """Return six exact density records in a mostly-plus oriented orthonormal frame.

    R maps full four-index tuples to lower Riemann components. jet maps
    ordered (outer-to-inner) derivative tuples to sparse ascending four-form
    components. C maps ascending three-form tuples to components. Inputs
    are integers or Fraction instances, with absent entries interpreted as zero.
    """
    R = {k: Fraction(x) for k,x in R.items() if x}
    jet = {ds: {k: Fraction(x) for k,x in G.items() if x} for ds,G in jet.items()}
    C = {k: Fraction(x) for k,x in C.items() if x}
    t8, lovelock, trace4, trace2sq = geometry_values(R, C)
    return {
        'geometry_000': t8,
        'geometry_001': lovelock,
        'geometry_002': trace4,
        'geometry_003': trace2sq,
        'quartic_000': odd_geometry_value(R, jet),
        'quartic_001': quartic_value(jet),
    }
