"""One spatial plane of unit sectional curvature, with the other nine directions flat."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "action"))
from read import density

# R_1212 = 1. Supply all lower components, including their antisymmetric partners.
R = {(1, 2, 1, 2): 1, (2, 1, 2, 1): 1, (2, 1, 1, 2): -1, (1, 2, 2, 1): -1}
terms = density(R, {(): {}}, {}, {})
assert terms["geometry_000"] == 576 // 96
assert terms["geometry_001"] == 0   # No four disjoint curvature planes.
assert sum(terms.values()) == 6
print("Curvature density =", sum(terms.values()))
