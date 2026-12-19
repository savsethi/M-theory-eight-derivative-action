# Rigidity and the M-theory Effective Action through Eight Derivatives

Savdeep Sethi · Working draft · 19 December 2026

## Editing in Overleaf

Choose [paper.tex](paper.tex) as the main document and compile with pdfLaTeX and BibTeX. Keep [utphys.bst](utphys.bst) alongside [references.bib](references.bib) in the project root. The title and abstract are in [paper.tex](paper.tex). The introduction has its own file so it can be edited independently. Add citations to [references.bib](references.bib). When moving edits by hand, compare the changed files with the last imported revision before replacing them.

| Section | Source |
|---|---|
| 1. Introduction | [introduction.tex](introduction.tex) |
| 2. Uniqueness | [uniqueness.tex](uniqueness.tex) |
| 3. Existence and normalization | [existence.tex](existence.tex) |
| 4. The bosonic action | [reconstruction.tex](reconstruction.tex) |
| 5. Scattering amplitudes and flux backgrounds | [flux.tex](flux.tex) |
| 6. Discussion and Note Added | [discussion.tex](discussion.tex) |
| Appendices A–C | [Kinematics](kinematics.tex), [locality](locality.tex), [superspace](superspace.tex) |
| Appendices D–E | [Normalization](normalization.tex), [counting](counting.tex) |

Build the paper locally or export the committed sources for Overleaf.

~~~sh
latexmk -pdf -interaction=nonstopmode -halt-on-error paper.tex
git archive --format=zip -o SSG-002-Overleaf-BibTeX.zip HEAD ':(top,glob)*.tex' references.bib utphys.bst
~~~

## Companion note

[A Field Redefinition Relating Two Eight-Derivative Actions in Eleven Dimensions](comparison/field-redefinition.pdf) · [LaTeX source](comparison/field-redefinition.tex) · [Data and conventions](comparison/README.md)

The note gives the nonlinear change of variables relating our bosonic action to that of Bobev and Gautason, including the surface term at first order in the eight-derivative correction.

## Electronic supplement

- [Curvature calculation](supplement/curvature.py). Run `python3 -B supplement/curvature.py` with SymPy to check the parallel spinor, the six independent four-graviton measurements and their Einstein amplitudes.
- [Reconstruction and eight-particle prediction](amplitudes/reconstruction/README.md). Solve for the 579 couplings and five scalar weights, then compare the action with factorization for the four polarizations in Section 5.
- [Invariant counts](supplement/minweight.py). Run `python3 -B supplement/minweight.py` to reproduce the minimum-weight counts in Appendix E.
- [Amplitude separation](ancillary/checks/separation.py). Run `python3 -B ancillary/checks/separation.py` with python-flint for the six-point minors and the single-row deletion test at eight points. Both use the archived response matrices.
- [Operator index](action/INDEX.md) and [conventions](action/README.md). Start here to look up a contraction or evaluate the action using only Python.
- [Couplings](action/couplings.jsonl), [grouped expressions](action/definitions.md) and [schema](action/schema.json). The 1,615 records include grouped expressions and zero coefficients.
- [Eight-point measurements](amplitudes/README.md). Check the signed sums and the extra kinematic point.
- [Field shifts and current](comparison/field-redefinitions.jsonl). The full expressions include the differentiated terms.
- [Computational guide](Guide.md) and [coefficient tables](COUPLINGS.md). These cover the original reconstruction, projection and background calculations.

Identifying the representative with the bosonic projection of the supersymmetric invariant still depends on the physical inputs in Section 4.
