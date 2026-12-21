# Eight-point examples

For the reconstruction in Section 4 and the four rational amplitudes in Section 5, see [Reconstruction](reconstruction/README.md).

The earlier checks here use the thirteen degree-32 states s0 through s10, d19 and d21, plus the additional point fresh. W0 and W1 are separate degree-16 controls. The same input keys identify rows across all files. Run `python3 verify.py` from this directory to verify the stored sums and kinematic data using the Python standard library. This check does not regenerate the amplitudes.

- [input.json](input.json) gives angle and square spinors, ordered polarization labels, waves and an overall scale. Each wave is the covector p followed by three factors of the decomposable three-form polarization. Use the split frame with negative entries 0 and 2. Continue covector component 2 by multiplying by i for the mostly plus frame. The W states have an overall normalization of 16.
- [manifest.json](manifest.json) records the nonzero channel squares and input digests. Channels use zero-based leg labels. A set of four legs and its complement are equivalent.
- [results.json](results.json) gives the rational Ward contributions singlet, Hessian and local, where available. The rational fields use strings. SSG_mod gives residues of the eight-derivative insertion modulo 1000033. Its parent is the sum of lower, Mu and Xd. The other fields include subtotals and must not all be summed together.

For the [companion note](../comparison/field-redefinition.pdf), BG_parts gives the weighted contributions of the [Bobev–Gautason action](https://github.com/fridrikfreyr/M-theory-eight-derivatives/tree/d4d47c86bdb141c51da0822b46cb3064bd16bae3) in common units, and BG is their sum. See the [attribution and license](../action/NOTICE.md). These are evaluations with the supplied external waves. Shared lower-point conventions remain inputs.
