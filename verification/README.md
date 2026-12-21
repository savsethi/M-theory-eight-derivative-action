# Verification and original calculation

For a first evaluation, use the [standalone reader](../action/README.md). Here we retain the programs and intermediate data underlying the reconstruction. The [table guide](COUPLINGS.md) relates the original contraction words to the operator index. The archived subdirectories retain their original names so that the programs can locate the inputs.

## Run the checks

Use a fresh, writable copy of the repository with Python assertions enabled. The full calculation was tested with Python 3.14.8, SymPy 1.14.0, NumPy 2.4.6, python-flint 0.9.0 and Apple Clang with C++20, signed 128-bit integers and `-ftrapv`. Run these commands at the repository root.

~~~sh
python3 -B verification/test_examples.py
python3 -B verification/action.py
sh verification/check.sh > my-checks.txt
diff -u verification/checks.txt my-checks.txt
python3 -B verification/analytic/curvature.py
python3 -B verification/analytic/minweight.py
python3 -B verification/checks/separation.py
sh verification/replay.sh > my-replay.txt
~~~

The first command compares the exact totals printed by the two guide examples in fresh Python processes. The next command runs the original evaluator on a curved example and on flat space. The analytical checks cover the cubic normalization, Clifford algebra, periods and saturation. The curvature program checks the seven contractions in Appendix E. The separation calculation tests which individual measurements can be dropped at fixed lower data.

The full replay recomputes the fit from stored responses and checks the projection, ranks and backgrounds. It regenerates `comparison.json`, `decomposition.json`, `electric.json` and `magnetic.json` under [checks](checks/). Compare the output with [replay.txt](replay.txt). Paths and formatting can vary by installation. No external checkout or online access is required. See also the [amplitude reconstruction](../amplitudes/reconstruction/README.md).

## Original evaluator

Start a fresh Python interpreter in the `verification` directory. The original [action.py](action.py) takes curvature dyads. The standalone reader takes components of the Riemann tensor.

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

The example tests contractions on formal component data. It need not be an on-shell solution or admit arbitrary choices of higher derivatives. For geometrical evaluations impose all tensor identities and derivative commutators on the inputs.

- Use Lorentz frame indices 0 through 10, mostly plus, with the time index first. Each dyad (w,A,B) adds w A_ab B_cd to the all-lower curvature. A and B are skew matrices.
- The second argument contains G and covariant derivatives through order four. Keys are tuples of derivative indices, outermost first. Values are dictionaries of increasing four-form components. The empty tuple gives G. The third argument gives the first derivative of the all-lower curvature keyed by singleton derivative tuples, with its components indexed by four indices. The last argument gives increasing components of C. Missing sparse entries are zero.
- The returned contributions include the characteristic density once in the anomaly entry. Sum the values in units of b4 times the volume form. Independent chart reconstruction is checked on import. The action with all coefficients supplied has no adjustable parameter other than the common normalization.

## Verify the comparisons

Within [checks](checks/) the following entry points are useful.

- compare.py converts the raw graph words with signs, checks the 27 annihilators and computes both coefficient vectors. decompose.py solves the 120-dimensional image problem. See the [metric generators](local/goal-024/flux_scheme_maps.json) and [form generators](local/goal-187/primary-form-image.json).
- control.py, fr.py, check_fr.py and sanity.py evaluate controls and round backgrounds. mixed.py and contract.cpp contract the words at five electric and five magnetic points. The fifth point checks interpolation. The magnetic checks use Eq. (E.2) at zero five-dimensional Weyl tensor. metric.py and metric223.py implement separate metric checks.
- solve.py refits the 579 coefficients over the rationals, evaluates all 669 residuals, tests a correlated perturbation of two targets, and computes the sensitivity ranks. ranks.py uses independent modular elimination with a different ordering. They give two valid choices of seven extra rows. The companion note uses the ordering of ranks.py.
- The input amplitudes, nonlinear lower-vertex subtractions and direct and induced response matrices in the ledgers are data. This archive does not rederive every sewn amplitude from first principles. The pure octic calculation tests the projection alone. The [full field redefinition](../comparison/README.md) and [the companion note](../comparison/field-redefinition.pdf) treat the derivative sectors separately. The rank perturbation is a sensitivity calculation, with no evidence for a physical mismatch.

## Attribution

The unchanged files in [bg/action](bg/action/) and the accompanying [license](bg/LICENSE) are from Nikolay Bobev and Friðrik Freyr Gautason, [The eight-derivative action of eleven-dimensional supergravity](https://arxiv.org/abs/2612.29286v1), [companion repository at d4d47c86bdb141c51da0822b46cb3064bd16bae3](https://github.com/fridrikfreyr/M-theory-eight-derivatives/tree/d4d47c86bdb141c51da0822b46cb3064bd16bae3). Copyright 2026 the authors, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Our scripts convert the scalar coefficients to common units and produce separate comparison outputs. The source files are unchanged.
