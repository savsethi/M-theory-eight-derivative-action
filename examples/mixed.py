"""The R2G4_000 contraction in Section 4, on formal point data."""
from fractions import Fraction
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "action"))
from read import density, records

key = "R2G4_000"
record = next(row for row in records() if row["id"] == key)
coefficient = Fraction(record["coefficient"])
assert coefficient == Fraction(-17, 9216)

R = {(1, 2, 1, 2): 1, (2, 1, 2, 1): 1, (2, 1, 1, 2): -1, (1, 2, 2, 1): -1}
G = {(): {(1, 2, 3, 4): 1}}
term = density(R, G, {}, {}, ids=[key])[key]
# R_abcd R^abcd = 4. Each unrestricted G_abcd G^abcd is 4! = 24.
assert term == coefficient * 4 * 24**2 == Fraction(-17, 4)
print(key, "coefficient =", coefficient, "contribution =", term)
