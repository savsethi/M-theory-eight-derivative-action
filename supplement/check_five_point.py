#!/usr/bin/env python3
"""Exact five-point CJS residue and Ward-coordinate checks."""
from itertools import combinations, permutations
from math import prod

import sympy as sp


LEGS = tuple(range(5))
PAIRS = tuple(combinations(LEGS, 2))
LEFT = ((0, 1, 2, 4, 3), (0, 2, 1, 4, 3))
RIGHT = ((0, 1, 2, 3, 4), (0, 2, 1, 3, 4))


def bracket(u, v):
    return u[0] * v[1] - u[1] * v[0]


def clifford_frame():
    """Signed real Spin(7) Clifford matrices on the eight-spinor."""
    imaginary_products = {}
    for i, j, k in ((1, 2, 3), (1, 4, 5), (1, 7, 6), (2, 4, 6),
                    (2, 5, 7), (3, 4, 7), (3, 6, 5)):
        for a, b, c in ((i, j, k), (j, k, i), (k, i, j)):
            imaginary_products[a, b] = (c, 1)
            imaginary_products[b, a] = (c, -1)
    clifford = []
    for a in range(1, 8):
        matrix = sp.zeros(8)
        matrix[a, 0] = 1
        matrix[0, a] = -1
        for b in range(1, 8):
            if a != b:
                c, sign = imaginary_products[a, b]
                matrix[c, b] = sign
        clifford.append(matrix)
    for i in range(7):
        for j in range(7):
            assert clifford[i] * clifford[j] + clifford[j] * clifford[i] == -2 * int(i == j) * sp.eye(8)

    return clifford


def spin_seven_volume_form():
    """Return the Cayley form for an explicit real Clifford frame."""
    clifford = clifford_frame()

    def exterior_action(rotation, basis):
        index = {ordered: column for column, ordered in enumerate(basis)}
        block = sp.zeros(len(basis))
        for column, wedge in enumerate(basis):
            for slot, entry in enumerate(wedge):
                for replacement in range(8):
                    coefficient = rotation[replacement, entry]
                    changed = wedge[:slot] + (replacement,) + wedge[slot+1:]
                    if coefficient and len(set(changed)) == len(wedge):
                        sign = (-1)**sum(i > j for i, j in combinations(changed, 2))
                        block[index[tuple(sorted(changed))], column] += coefficient * sign
        return block

    rotations = [clifford[0] * clifford[j] for j in range(1, 7)]
    # Their commutators generate all remaining Clifford bivectors.
    dimensions = []
    cayley = None
    for degree in range(9):
        basis = list(combinations(range(8), degree))
        stacked = sp.Matrix.vstack(*(exterior_action(rotation, basis) for rotation in rotations))
        invariants = stacked.nullspace()
        dimensions.append(len(invariants))
        if degree == 4:
            cayley = {wedge: c for wedge, c in zip(basis, invariants[0]) if c}
    assert dimensions == [1, 0, 0, 0, 1, 0, 0, 0, 1]
    assert len(cayley) == 14 and set(cayley.values()) == {-1, 1}
    print(f"Spin(7) exterior invariants {dimensions}; Cayley form terms {len(cayley)}")
    return cayley
