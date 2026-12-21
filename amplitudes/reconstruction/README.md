# Reconstructing the couplings and testing the action

Run these commands from the root of the repository. The calculation uses Python 3, python-flint and SymPy. The versions used here were 3.14, 0.9.0 and 1.14, respectively.

~~~sh
python3 -B amplitudes/reconstruction/coordinates.py
python3 -B amplitudes/reconstruction/solve.py --recompute
python3 -B amplitudes/reconstruction/scalars.py
~~~

## Sections 4 and 5

[coordinates.py](coordinates.py) converts the 13 spinor charts and 658 sets of polarizations in [states.json](states.json) to explicit waves. The metric has negative directions 0 and 2. The labels 2 and 3 refer to the transverse null pair and 4 through 10 to the internal unit covectors. A pair denotes the sum of the two ordered dyads. The label `[-1,i,k]` gives the difference of the diagonal tensors in directions `i` and `k`. A triple of positive labels gives the three factors of a wedge product in order.

[solve.py](solve.py) uses the state names to join [measurements.jsonl](measurements.jsonl) to the five response tables under [verification/local](../../verification/local) and the two rows in [additional.json](additional.json). It checks the state and response digests before forming each equation. The right hand side is `pole + hessian` less the sum of the entries of `parents`. These terms, the scalar columns `T` and the action responses are tabulated inputs to the reconstruction.

Order the columns as `R7`, `C7` and `G8`, with increasing operator index in each group. Sort the `basis` rows lexicographically by name within each sector, in the order `R7`, `C7` and `C8`, to reproduce the three determinants. The next five rows in order are `vv2`, `w9`, `C392-2001`, `more0` and `more1`. The program solves the equations over the rationals and checks the 74 unused rows before reading [the published coefficients](../../action/couplings.jsonl) for comparison.

The four keys in [experiment.json](experiment.json) are the integers obtained by summing `2**j` over the legs in each set I of Section 5. Each leg supplies a momentum followed by three polarization factors. The action prediction adds the contributions in `parents` to the contraction of the recovered coefficients with the row `M + X`, where `+` here means concatenation. The program also checks the effect of a unit change in the input `probe4` on each prediction and on their sum.

With `--recompute`, [scattering.py](scattering.py) builds the four external states from the table in the paper. It calculates the pole and scalar Hessian contributions by factorization using [residues.py](residues.py) and [external.py](external.py), independently of the action coefficients. The program checks both contributions separately for each polarization. Omitting the flag uses the stored amplitudes. In either case the sum is `195021217001096/225`. The action responses and lower interaction sums remain inputs in both modes.

## Appendix D

[scalars.py](scalars.py) checks the invariant multiplicities and evaluates the volume along scalar geodesics. It can be run separately with SymPy.
