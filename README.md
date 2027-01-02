# Repeated changes in speed selection and front reversal in a diffusive SIS model with vaccination

Junyou Zhao · School of Mathematical Sciences, Nankai University

[Read the paper](SIS-travelling-fronts.pdf) · [LaTeX source](main.tex) · [Computational checks](verification/README.md)

Preprint DOI: https://doi.org/10.5281/zenodo.25888746

The paper studies how increasing the vaccination rate can slow a traveling front while changing its speed selection mechanism three times. It also relates the last transition to front reversal and the saddle-node threshold.

## Reproduce the calculations

From the repository root, run the following with Python 3:

```sh
cd verification
python -B verify.py --tex ../main.tex
```

The scripts check selected inequalities, numerical certificates, tables and figure coordinates. See the [verification guide](verification/README.md) for optional symbolic checks and the independent numerical comparison.

## Compile the paper

From the repository root, run `pdflatex main.tex` twice to resolve cross-references. The figures and bibliography are included in the source.
