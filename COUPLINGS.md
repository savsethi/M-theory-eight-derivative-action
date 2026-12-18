# Couplings and conventions

The equation labelled `eq:action` in [reconstruction.tex](reconstruction.tex) defines the representative. The [Python evaluator](ancillary/action.py) includes the four- and five-field parents as well as the six families tabulated here. Use [the guide](Guide.md) for the inputs to the evaluator and for the comparison data.

For a direct lookup use the [operator index](action/INDEX.md) and [standalone reader](action/README.md). The tables below are the underlying reconstruction inputs.

## Reading the tables

| Field content | Manuscript | Entries | Contractions and exact multipliers |
| --- | --- | ---: | --- |
| $R^2G^4$ | $a_{sj}O_{sj}$ | 120 | [r2g4.json](ancillary/local/goal-332/root/r2g4.json) |
| $RG^5\nabla$ | $a_{sj}O_{sj}$ | 237 | [rg5.json](ancillary/local/goal-332/root/rg5.json) |
| $G^6\nabla^2$ | $a_{sj}O_{sj}$ | 348 | [g6fit.json](ancillary/local/goal-332/root/g6fit.json) |
| $RG^6$ | $r_j H_j$ | 172 | `R7_000` through `R7_171` |
| $G^7\nabla$ | $z_j Z_j$ | 260 | `C7_000` through `C7_259` |
| $G^8$ | $d_j D_j$ | 147 | `G8_000` through `G8_146` |

The first three files contain ordered pairs of a contraction word and a rational coefficient. The last three families share [free.json](ancillary/local/goal-332/root/free.json) for the words and [fit.json](ancillary/local/goal-412/data/fit.json) for the solution. Join on the exact identifier and read `rules[id].origin` as a rational string. Indices begin at zero. The counts describe entries in this presentation.

Run this example from the repository root using Python 3.

```python
from fractions import Fraction
import json
from pathlib import Path

base = Path("ancillary/local")
words = json.loads((base / "goal-332/root/free.json").read_text())
fit = json.loads((base / "goal-412/data/fit.json").read_text())
assert not fit["free"] and all(not v["linear"] for v in fit["rules"].values())
assert words.keys() == fit["rules"].keys()
entries = {k: (w, Fraction(fit["rules"][k]["origin"])) for k, w in words.items()}
assert entries["G8_122"][1] == Fraction(-41, 43008)
print(entries["G8_122"])
```

## Conventions

Use mostly plus signature, frame indices 0 through 10, $g=\eta+h$, $G=dC$ and incoming covectors with $\partial\mapsto ip$. The curvature satisfies $[\nabla_a,\nabla_b]v^c=R^c{}_{dab}v^d$. Derivative indices are outermost first. The evaluator returns contributions in units of $b_4$ times the volume form and includes the characteristic term once in `anomaly`.

Equal letters in an even word contract with inverse metrics. For the integer words, [odd_spec and exterior](ancillary/local/goal-332/root/action332.py) implement the slot and wedge conventions. The first integer selects the differentiated field. Preserve the order of residual blocks, place the residual derivative last and include each residual block factorial when using unrestricted component sums.
