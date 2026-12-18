# Rigidity and the Eight-Derivative Action of Eleven-Dimensional Supergravity

Savdeep Sethi · Working draft · 18 December 2026

## Editing the manuscript

Open [paper.tex](paper.tex) as the main document in Overleaf. Use pdfLaTeX with BibTeX. These four files at the project root are sufficient.

| File | What to edit |
| --- | --- |
| [paper.tex](paper.tex) | Title, abstract, introduction, rigidity argument, normalization and closing material |
| [reconstruction.tex](reconstruction.tex) | Counting interactions and reconstructing the action from amplitudes |
| [flux.tex](flux.tex) | Comparison of the actions, parallel flux checks and discussion |
| [references.bib](references.bib) | BibTeX entries for all sections |

When moving edits by hand, copy only the files you changed. Check the GitHub diff against your last import before replacing a file. If both copies changed, merge the affected passages. Include new citation keys and their BibTeX entries in the same commit. The build regenerates `paper.bbl`.

Run the first command to compile locally. The second makes a source ZIP for a new Overleaf project from the current Git commit.

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error paper.tex
git archive --format=zip -o SSG-002-Overleaf-BibTeX.zip HEAD paper.tex reconstruction.tex flux.tex references.bib
```

## Companion material

- [Couplings and conventions](COUPLINGS.md) maps the manuscript notation to the machine-readable data.
- [Computational guide](Guide.md) gives the dependencies, examples, verification commands and attribution for the comparison data.
- [Local evaluator](ancillary/action.py) implements the candidate representative. [Analytical checks](supplement/) and [comparison scripts](ancillary/checks/) are separate from the TeX build.

The initial commit preserves the December 18 draft. Its reconstruction uses stored amplitude inputs. Replaying the coefficient solve does not independently derive those inputs or establish a full nonlinear field redefinition.
