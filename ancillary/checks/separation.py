"""Exact six-point ranks and the eight-point deletion test at fixed lower data."""
import json
from pathlib import Path

from flint import fmpq, fmpq_mat

data = Path(__file__).resolve().parents[1] / "local"

def load(folder, name):
    return json.loads((data / folder / "data" / (name + ".json")).read_text())

# These tests start with the tabulated responses. They do not generate
# amplitude targets, choose a field redefinition or fit new coefficients.
couplings = data.parents[1] / "action" / "couplings.jsonl"
action = list(map(json.loads, couplings.read_text().splitlines()))
for sector, filename, size in [("R2G4", "rows", 120), ("RG5", "oddrows", 237),
                               ("G6", "g6rows", 348)]:
    lines = (data / "goal-332" / "root" / (filename + ".jsonl")).read_text().splitlines()
    six = list(map(json.loads, lines))
    minor = fmpq_mat([row["response"] for row in six if row["pivot"]])
    assert minor.nrows() == minor.ncols() == size and minor.det()
    coeff = fmpq_mat([[r["coefficient"]] for r in action if r["sector"] == sector])
    rhs = fmpq_mat([[fmpq(r["Y"]) - fmpq(r["B"])] for r in six])
    assert fmpq_mat([r["response"] for r in six]) * coeff == rhs
    print(sector, "measurements", len(six), "rank", size)

rows = load("goal-392", "ledger8") + load("goal-412", "new8")
ids = [row["name"] for row in rows]
assert len(set(ids)) == len(rows) == 187
pivots = load("goal-412", "minor")["G8"]["rows"]
assert len(set(pivots)) == len(pivots) == 147
positions = [ids.index(name) for name in pivots]
X = fmpq_mat([row["response"] for row in rows])
inverse = fmpq_mat([rows[i]["response"] for i in positions]).inv()
# The selected rows of D are the identity. Removing a selected row
# loses rank precisely when no other row sees its column.
D = (X * inverse).transpose().table()
supports = {}
for j, i in enumerate(positions):
    assert D[j][i] == 1
    if sum(map(bool, D[j])) == 1:
        supports[ids[i]] = sum(bool(inverse[k, j]) for k in range(147))
print("Rank-lowering deletions at fixed lower data:", len(supports), "of", len(rows))
print("Coefficients sensitive to probe4 alone:", supports["probe4"])
assert len(supports) == 119 and supports["probe4"] == 130
