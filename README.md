# Rigidity and the M-theory Effective Action through Eight Derivatives

Electronic supplement · Savdeep Sethi

The [operator index](action/INDEX.md) lists the bosonic interactions by field content. Each entry in [couplings.jsonl](action/couplings.jsonl) gives an exact rational coefficient and either a contraction or a reference to a [grouped expression](action/definitions.md). The 1,615 entries include zero coefficients. Section 4 of the paper explains the choice of fields and the amplitude inputs.

## Evaluate a coupling

Run the following from the top of the extracted repository with Python 3.11 or later. The examples use only the standard library.

~~~sh
python3 -B -S examples/mixed.py
~~~

The first term in the $R^2G^4$ table gives

~~~text
R2G4_000 coefficient = -17/9216 contribution = -17/4
~~~

The coefficient multiplies $(R_{abcd}R^{abcd})(G_{efgh}G^{efgh})^2$. The [example](examples/mixed.py) takes $R_{1212}=G_{1234}=1$, with the remaining components fixed by symmetry or set to zero. The two contractions give 4 and 24, respectively. Thus the contribution in units of $b_4$ is $-17\times 4\times 24^2/9216=-17/4$.

## Evaluate the density

~~~sh
python3 -B -S examples/curvature.py
python3 -B -S examples/electric.py
~~~

The [curvature example](examples/curvature.py) gives 6 for one curved spatial two-plane. The [electric example](examples/electric.py) evaluates the full density on two products with parallel flux from Section 5. At equal charges the curvature and flux terms cancel.

| Charges | Curvature | Flux | Total |
|---|---:|---:|---:|
| (1, 0, 0) | 684126 | 23490 | 707616 |
| (1, 1, 1) | 11534238 | −11534238 | 0 |

Use [action/read.py](action/read.py) for your own fields. The [reader guide](action/README.md) explains the frame, normalization, derivative ordering and treatment of forms. The entire [action](action/) directory works on its own. Run its tests with `(cd action && python3 -B -S tests.py)`.

## Reproduce the calculations

- The [amplitude calculation](amplitudes/reconstruction/README.md) reconstructs the couplings from the response tables and checks the eight-particle prediction by factorization.
- The [companion note](comparison/field-redefinition.pdf) gives the nonlinear field redefinition relating our action and that of Bobev and Gautason. The [comparison files](comparison/README.md) include the local shifts and surface current.
- The [verification guide](verification/README.md) covers the original evaluator, checks against the standalone reader, algebraic calculations and background tests. These calculations require additional software.

See [attribution](action/NOTICE.md) and the [license for the comparison data](verification/bg/LICENSE).
