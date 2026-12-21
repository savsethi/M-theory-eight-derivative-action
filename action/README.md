# Eleven-dimensional bosonic action · exchange format 1.0

Use [read.py](read.py) to evaluate the bosonic eight-derivative density at a point in the fields of Section 4. All inputs and outputs can be kept rational. The reader needs only this directory and the Python standard library.

Start at the [generated index](INDEX.md). [couplings.jsonl](couplings.jsonl) contains 1,615 records, including zero coefficients, grouped expressions and a ten-term lift included once. Keep each ID exactly once. These counts describe the presentation. Each line follows [schema.json](schema.json). IDs are stable for this version. Suffixes start at zero except B, which begins at one. All coefficients are reduced signed rational strings.

## Units and slots

Use mostly plus, increasing orientation, $G=dC$, $g=η+h$, and $[∇_a,∇_b]V^c=R^c{}_{dab}V^d$. Start with $R*1-G∧*G/2-C∧G∧G/6$, with gravitational prefactor suppressed. Sum the returned entries and multiply once by $b_4$ and the oriented volume. Use incoming covectors and $∂→ip$. Take $b_4=96c=-β/[768(2π)^4]$, where $β$ multiplies $C∧X_8$ and $192(2π)^4X_8=\mathrm{tr}(\mathcal R^4)-(\mathrm{tr}(\mathcal R^2))^2/4$. The two characteristic records already include this coupling. Overall physical scale is external.

* **paired** supplies a slot word for each Riemann tensor R or four-form G. All indices are lower. The last four are tensor slots. Earlier letters are covariant derivatives from outermost to innermost. Each repeated letter uses one inverse metric with unrestricted sums. For example R2G4_000 has multiplier $-17/9216$ on $(R_{abcd}R^{abcd})(G_{efgh}G^{efgh})^2$.
* **exterior** supplies an ordered derivative list and lists of contracted leading indices for each skew group, two groups of two on R and one of four on G. Pair nonnegative labels by inverse metrics. Wedge the remaining indices in tensor order, then group order, using increasing indices within each residual group. In an unrestricted sum divide by the factorial of each residual group length. Place a derivative labeled −1 last in the wedge. Extract the positive volume coefficient. No further symmetry factors enter.
* **formula** refers by ID to the six [expressions](definitions.md) and [machine definitions](definitions.json). The grouped evaluator includes their weights. The coefficient field records the same overall multiplier, so do not multiply it a second time.

## Offline example

Use Python 3.11 or newer with integers or exact fractions. Run the following from this directory.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B -S tests.py
~~~

~~~python
from read import density
R = {(1,2,1,2): 1, (2,1,2,1): 1, (2,1,1,2): -1, (1,2,2,1): -1}
values = density(R, {(): {(1,2,3,4): 1}}, {}, {})
print(values["R2G4_000"], sum(values.values()))
~~~

The first value is `-17/4`. The second sums all sectors on these formal data. To evaluate just one entry, pass `ids=["R2G4_000"]` to `density`.

Supply full lower Riemann components, a map from derivative tuples through order four to increasing four-form components, the corresponding first derivative map for R with full Riemann slots, and the increasing potential components. Empty derivative tuple means undifferentiated. Sparse omissions mean zero. The caller enforces the differential identities and supplies all connection terms. Some tests intentionally use formal tensors. Dense points can be expensive. Optional fifth argument selects IDs.

## Octic comparison

[shifts.json](shifts.json) is a particular weight-six shift for the pure algebraic eight-flux projection in these units, our representative minus the weighted comparison action divided by 96. Use each exact weight once. Source is a zero-based generator label within each family. J_open contracts paired labels of six Gs, symmetrizes the two remaining lower slots with weight one and raises both. J_trace multiplies the scalar by the inverse metric. U is the additive potential shift $-*L(\mathrm{Hess}\,f)$ for the listed eight-form-factor scalar word f. Use the form metric to identify both gradient slots and wedge them with L. Count both orders of each indicated unordered pair, with the indicated slot order. Pairs that share an edge vanish. Include the Einstein tensor contracted with J and the pairing of U with $*d*G$ when varying the leading action. The companion note treats the full change of variables, including the terms with derivatives. See [attribution](NOTICE.md).
