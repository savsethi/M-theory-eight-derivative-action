"""Section 5. Evaluate the electric product in a mostly-plus frame."""
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "action"))
from read import density


def electric(q):
    """Parallel curvature and flux on AdS2 x Sigma1 x Sigma2 x Sigma3 x S3."""
    x = [charge**2 for charge in q]
    A = sum(x)
    B = sum(a*b for a, b in combinations(x, 2))
    planes = {(0, 1): -12*A}
    flux = {}
    for i, charge in enumerate(q):
        a, b = 2*i + 2, 2*i + 3
        planes[a, b] = 6*A - 18*x[i]
        if charge:
            flux[0, 1, a, b] = 6*charge
    for a, b in combinations((8, 9, 10), 2):
        planes[a, b] = 3*A

    # R_abab = k g_aa g_bb. Only the AdS plane contains the time index.
    R = {}
    for (a, b), k in planes.items():
        if k:
            value = -k if a == 0 else k
            R[a,b,a,b] = R[b,a,b,a] = value
            R[a,b,b,a] = R[b,a,a,b] = -value

    # All covariant derivatives vanish. The Pontryagin forms vanish as well.
    terms = density(R, {(): flux}, {}, {})
    metric = terms["geometry_000"] + terms["geometry_001"]
    total = sum(terms.values())
    assert total == 7776*(A*A - 3*B)*(91*A*A - 81*B)
    print(f"q = {q}    curvature = {metric}    flux = {total - metric}    total = {total}")
    return total


if __name__ == "__main__":
    unequal = electric((1, 0, 0))
    equal = electric((1, 1, 1))
    assert (unequal, equal) == (707616, 0)
