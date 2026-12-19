# Rigidity and the M-theory Effective Action through Eight Derivatives

Working manuscript, 19 December 2026. The source includes the analytical argument, a conditional bosonic representative, exact comparison data and numerical checks. All directories are relative to the repository root.

## Build and replay

From the extracted directory, run the following commands in a writable copy. TeX Live with latexmk, pdfLaTeX and BibTeX suffices. BibTeX uses utphys.bst and references.bib to generate paper.bbl during the build. The scripts use Python, SymPy, NumPy, python-flint and a C++20 compiler supporting signed 128-bit integers and -ftrapv. Tested with Python 3.14.8, SymPy 1.14.0, NumPy 2.4.6, python-flint 0.9.0 and Apple Clang. Run with Python assertions enabled.

~~~sh
latexmk -pdf -interaction=nonstopmode -halt-on-error paper.tex
sh check.sh > my-checks.txt
diff -u checks.txt my-checks.txt
sh ancillary/replay.sh > my-replay.txt
~~~

The two scripts are independent. The first covers the Clifford, cubic, wave, normalization, period and saturation checks of the analytical argument. The second recomputes the late coefficient solve from stored responses, evaluates both actions on the indicated backgrounds and performs the projection and rank checks. It rewrites comparison.json, decomposition.json, electric.json and magnetic.json under ancillary/checks. See replay.txt for the reference output. Some paths and formatting can vary by installation. No external checkout or online access is required.

## Read the action

The complete covariant candidate is in ancillary/action.py. The numbered directories under ancillary/local keep the original calculation identifiers, since several of the evaluators import one another. Start a fresh Python interpreter in ancillary.

~~~python
import action
import sympy as s
assert len(action.coefficients) == 579
print(action.coefficients["G8_122"])
X = s.zeros(11)
X[1,2], X[2,1] = 1, -1
parts = action.density([(1,X,X)], {(): {(1,2,3,4): 1}}, {}, {})
print(parts["R3G2"], parts["r2g4"], sum(parts.values()))
~~~

The example tests contractions on formal component data. It need not be an on-shell solution or admit arbitrary vanishing higher jets. For geometrical evaluations impose all tensor identities and derivative commutators on the inputs.

- Use Lorentz frame indices 0 through 10, mostly plus, with the time index first. Each dyad (w,A,B) adds w A_ab B_cd to the all-lower curvature. A and B are skew matrices.
- The second argument contains G and covariant derivatives through order four. Keys are tuples of derivative indices, outermost first. Values are dictionaries of increasing four-form components. The empty tuple gives G. The third argument gives the first derivative of the all-lower curvature keyed by singleton derivative tuples, with its components indexed by four indices. The last argument gives increasing components of C. Missing sparse entries are zero.
- The returned contributions include the characteristic density once in the anomaly entry. Sum the values in units of b4 times the volume form. Independent chart reconstruction is checked on import. The action with all coefficients supplied has no adjustable parameter other than the common normalization.
- The sextic words and multipliers are in local/goal-332/root/r2g4.json, rg5.json and g6fit.json. Higher words are in free.json in the same directory. Read the signed rational origin for each R7, C7 or G8 name in local/goal-412/data/fit.json. The field conventions and residual block factorials are specified in Section 4.

## Verify the comparisons

Within ancillary/checks the following entry points are useful.

- compare.py converts the raw graph words with signs, checks the 27 annihilators and computes both coefficient vectors. decompose.py solves the 120-dimensional image problem. The metric and form generators are in local/goal-024/flux_scheme_maps.json and local/goal-187/primary-form-image.json.
- control.py, fr.py, check_fr.py and sanity.py evaluate controls and round backgrounds. mixed.py and contract.cpp contract the words at five electric and five magnetic points. The fifth point checks interpolation. The magnetic checks use Eq. (E.2) at zero five-dimensional Weyl tensor. metric.py and metric223.py implement separate metric checks.
- solve.py refits the 579 coefficients over the rationals, evaluates all 669 residuals, tests a correlated perturbation of two targets, and computes the sensitivity ranks. ranks.py uses independent modular elimination with a different ordering. They give two valid choices of seven extra rows. The companion note uses the ordering of ranks.py.
- The input amplitudes, nonlinear lower-vertex subtractions and direct and induced response matrices in the ledgers are data. This archive does not rederive every sewn amplitude from first principles. The pure octic calculation tests the projection alone. The [full field redefinition](comparison/README.md) and [the companion note](comparison/field-redefinition.pdf) treat the derivative sectors separately. The rank perturbation is a sensitivity calculation, with no evidence for a physical mismatch.

## Attribution

The unchanged files in ancillary/bg/action and the accompanying LICENSE are from Nikolay Bobev and Friðrik Freyr Gautason, [The eight-derivative action of eleven-dimensional supergravity](https://arxiv.org/abs/2612.29286v1), [companion repository at d4d47c86bdb141c51da0822b46cb3064bd16bae3](https://github.com/fridrikfreyr/M-theory-eight-derivatives/tree/d4d47c86bdb141c51da0822b46cb3064bd16bae3). Copyright 2026 the authors, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Our scripts convert the scalar coefficients to common units and produce separate comparison outputs. The source files are unchanged.
