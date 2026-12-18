"""Independent rational check of the gravitational-spinor ideal's saturation."""
import sympy as sp

x = sp.symbols("x0:32")
I = sp.I
charge_indices = (1, 3, 5, 7, 9)

def clifford(indices, state):
    coefficient = sp.S.One
    for index in reversed(indices):
        if index == 10:
            coefficient *= (-1) ** state.bit_count()
            continue
        bit = 1 << (index // 2)
        coefficient *= (-1) ** (state & (bit - 1)).bit_count()
        if index % 2:
            coefficient *= -I if state & bit else I
        state ^= bit
    return state, coefficient

def quadric(index):
    result = sp.S.Zero
    for a in range(32):
        b, coefficient = clifford(charge_indices + (index,), a)
        result += coefficient * x[a] * x[b]
    return result

orthogonal = [quadric(j) for j in range(11)]
null = [orthogonal[j] + sign * I * orthogonal[j + 1]
        for j in range(0, 10, 2) for sign in (1, -1)]
null.append(orthogonal[-1])
variables = (*x[1:], x[0])
quadrics = []
for z in null:
    poly = sp.Poly(z, *variables, extension=I)
    quadrics.append(sp.Poly(poly.monic().as_expr(), *variables, domain=sp.QQ))
assert [len(g.terms()) for g in quadrics] == [8] * 10 + [16]
basis = sp.groebner(quadrics, *variables, order="grevlex", domain=sp.QQ)
leading_powers = [g.monoms(order="grevlex")[0] for g in basis.polys]
assert len(basis) == 119
assert all(m[-1] == 0 for m in leading_powers)
assert all(basis.reduce(g.as_expr())[1] == 0 for g in quadrics)
u, v = sp.symbols("u v")
control = sp.groebner((u * v, v * v), u, v, order="grevlex", domain=sp.QQ)
assert any(g.monoms(order="grevlex")[0][-1] > 0 for g in control.polys)
print("Independent QQ grevlex: 119 basis elements, all leading monomials avoid x0; positive and zero-divisor controls pass")
