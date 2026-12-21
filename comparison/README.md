# A Field Redefinition Relating Two Eight-Derivative Actions in Eleven Dimensions

[Read the companion note](field-redefinition.pdf) · [LaTeX source](field-redefinition.tex)

To build the note from the repository root, run the following command. The bibliography database and style are included here.

~~~sh
(cd comparison && latexmk -pdf -interaction=nonstopmode -halt-on-error field-redefinition.tex)
~~~

## Local change of variables

Use [field-redefinitions.jsonl](field-redefinitions.jsonl) for the full map in Section 1 of the companion note. Starting with the Bobev–Gautason Lagrangian, replace the inverse metric by $g^{ab}+b_4 J^{ab}$ and the potential by $C+b_4 U$. Keep first order and add the surface term given in Eq. (1) of the note. The inverse map reverses the signs to this order. The separate [projected octic shift](../action/shifts.json) illustrates a quotient calculation. Do not add it to this map.

## Decoding one row

Each JSON array is ordered as follows.

| Position | Meaning |
|---|---|
| 0 | J for the inverse metric, U for the three-form, j for the current |
| 1 | Number of covariant tensor factors, excluding the volume tensor |
| 2, 3 | Source block and contribution label, which can recur |
| 4 | Signed rational multiplier as a string |
| 5 | Ordered list of tensor words |
| 6 | Free labels paired with a test tensor |

The first character identifies R for the Riemann tensor, G for the four-form, P for the Ricci tensor, M for the kinetic term $(*d*G)_{ijk}=\nabla^aG_{aijk}$ and E for the upper volume tensor. The final 4, 4, 2, 3 and 11 letters, respectively, are tensor indices. Earlier letters are covariant derivatives, outermost first. R, G, P and M have lower slots. Contract repeated labels within a row with the metric of the required variance. Equal free labels give a metric trace.

Sum every row exactly once, including integrations by parts in j. Raise the two free output slots of the metric coefficient and the free vector slot of the current. Keep the three-form output covariant. For the raw J sum B, take $J^{ab}=B^{(ab)}-g^{ab}B^c{}_c/9$. The U rows already contain the factor of six. Antisymmetrize the three free indices with unit weight. The surface current in the change of variables is the contraction of j with the volume form minus the variational surface term of the leading Lagrangian.

For example the first row contributes $-1/2$ times the product of the three tensors with words Gjjiabcd, Gabce and Gefgi, leaving d, f and g free before antisymmetrization. The two j indices are contracted derivatives on the first field strength.

The 29,719 rows count contributions before like terms are collected. The lowercase j is distinct from uppercase J. The SHA-256 digest of the ordered stream is recorded in [SHA256SUMS](SHA256SUMS).

[Comparison source](https://github.com/fridrikfreyr/M-theory-eight-derivatives/tree/d4d47c86bdb141c51da0822b46cb3064bd16bae3) © 2026 Nikolay Bobev and Friðrik Freyr Gautason, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We converted normalizations, expanded tensor contractions and calculated the differences, field shifts and currents. See the [retained license](../verification/bg/LICENSE). No endorsement is implied.

## Last step of the comparison

[octic.json](octic.json) gives the direct difference, stress and Chern–Simons contributions, in that order. The raw graph coefficients, basis coordinates and projected measurements are in words, coordinates and quotient, respectively. The reduction uses the eleven-dimensional graph basis supplied with the [verification programs](../verification/README.md). To verify the two deposited files run the following from this directory.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 verify.py
~~~
