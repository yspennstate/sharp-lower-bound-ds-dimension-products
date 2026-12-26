# A sharp lower bound for DS dimension under products and a counterexample to a stated product inequality

Zenodo: [doi:10.5281/zenodo.24720211](https://doi.org/10.5281/zenodo.24720211) (all versions).

**Author:** Yitzchak Shmalo (Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and Engineering, The Hebrew University of Jerusalem)

## Overview

This repository contains the LaTeX source, vector figures, compiled PDF, and reproducible verification suites for *A sharp lower bound for DS dimension under products and a counterexample to a stated product inequality*.

For nonempty total hypothesis classes $\mathcal{F} \subseteq Y^X$ and $\mathcal{G} \subseteq Z^W$ on nonempty domains with finite Daniely--Shalev-Shwartz dimensions $a = \operatorname{DSdim}(\mathcal{F})$ and $b = \operatorname{DSdim}(\mathcal{G})$, we prove the exact universal lower envelope
$$\operatorname{DSdim}(\mathcal{F} \otimes \mathcal{G}) \ge \max\{a, b, a + b - 2\},$$
attained for every $(a, b) \ge (0, 0)$ (in particular, full binary classes on $a$ and $b$ points satisfy $\operatorname{DSdim}(Y^{[a]} \otimes Z^{[b]}) = \max\{a, b, a + b - 2\}$). Taking $a = b = 2$ gives $\operatorname{DSdim}(\{0, 1\}^{\{1, 2\}} \otimes \{0, 1\}^{\{1, 2\}}) = 2 < 2 + 2 - 1 = 3$, disproving the lower bound $a + b - 1$ stated in Proposition 3(2) of Hanneke, Moran, and Waknine (COLT 2024) and Proposition 41(2) of its companion paper. Combining support spanning and density counting also yields the universal upper bound $\operatorname{DSdim}(\mathcal{F} \otimes \mathcal{G}) \le 2(a + b) - 1$ for $a + b > 0$.

## Repository contents

- `main.tex` / [`main.pdf`](main.pdf): Manuscript source and compiled PDF.
- `figures/`: Clean vector PDF figures (`fig1_ds_product_lower_envelope.pdf`, `fig2_binary_counterexample_structure.pdf`, `fig3_multiclass_referee_audit.pdf`).
- `explore.py`: Exact finite DS checker, independent brute-force subset checker, full-class grid enumeration ($1 \le n, m \le 4$), binary/multiclass product surveys, and support-spanning/density verification.
- `audit_product.py`: Separate tensor-generator and zero-factor exact audit.
- `independent_audit.py`: Clean-room independent exact suite with zero geometric pruning checking 7,092 product cases (1,726,494 coordinate samples, 7,364,377 literal candidate subsets, 65,535 quaternary two-point classes, 1,016 exact rational support/density tests).
- `make_figures.py`: Executes all three verification scripts and regenerates all three pure-vector PDF figures.

## Reproducibility

```bash
python3 make_figures.py
pdflatex main.tex && pdflatex main.tex
```

## License

Academic preprint and companion verification code.
