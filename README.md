# Arithmetic Renormalization of Lovász Theta: Sudler Products, Multiplicative Wilton Theory, and Modular Reciprocity

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25539194-blue.svg)](https://doi.org/10.5281/zenodo.25539194) · Originally published 2026-12-22 ([10.5281/zenodo.25539195](https://doi.org/10.5281/zenodo.25539195))

**Tavis Rudd** · December 2026 · [Read the paper (PDF)](https://tavisrudd.github.io/lovasz-theta-renormalization/main.pdf)

## Overview

We prove a global arithmetic regularity theory for the continuous extension $T:[2,\infty)\to[2,\infty)$ of the Lovász theta number of cycle powers, $T(a/c)=\vartheta(C_a^{c-1})$. Although $T$ has dense asymmetric power-law cusps $h^{1\mp 2/a}$ at every rational $a/c>2$, we show that $T$ is a nonlinear multiplicative deformation of Balazard–Martin's divisor Fourier series whose derivative is governed by Wilton's continued-fraction function. The engine is an exact Sudler-product factorization of the cusp coefficient and a uniform $O(a/p^2)$ Farey-neighbor transfer law, which also yields a closed single-Sudler reciprocity formula. Telescoping along convergents decomposes $\log(T'/2)$ into Wilton's function, the Marmi–Moussa–Yoccoz complex Brjuno trace, an odd-zeta jump series, and a globally continuous residual, producing continuous weight-$-1$ $\mathrm{PGL}_2(\mathbf{Z})$ transformation defects. Consequently, we classify arbitrary-approach differentiability of $T$, prove bi-absolute continuity with sharp local Sobolev thresholds, exact Pareto derivative tails, and optimal uniform Hölder exponents for both $T$ and $T^{-1}$, determine the multifractal spectrum of the complementary pure-jump Sudler staircase, and show that finite derivatives at computable inputs realize every Turing degree $\mathbf{d}\le\mathbf{0}'$.

## Contents

- `main.tex` / `main.pdf`: Full manuscript (Sections 1–8, Appendix A, bibliography).
- `figures/generate_figures.py`: Reproducible generator for all six grayscale-legible vector PDF figures (`fig1_divisor_collapse.pdf` through `fig6_pgl2_continuous_defect.pdf`).
- `verification/verify_all.py` and `verification/README.md`: Independent numerical verification suite and replay guide.
- `.zenodo.json`: Archival metadata.

## Build and Verification

```bash
make figures
make pdf
make verify
```

## AI assistance

This project was developed with extensive assistance from OpenAI Codex and
Anthropic Claude. Under the author's direction, the systems assisted with
proof exploration, literature research, exact computation, verification,
and manuscript drafting and revision. The author checked the resulting
arguments, computations, code, and cited sources, reviewed and edited all
AI-assisted material, and assumes responsibility for all content.

## Citation

Tavis Rudd, *Arithmetic Renormalization of Lovász Theta: Sudler Products, Multiplicative Wilton Theory, and Modular Reciprocity*, December 2026. DOI: [10.5281/zenodo.25539194](https://doi.org/10.5281/zenodo.25539194).

## License

Creative Commons Attribution 4.0 International. [License text](LICENSE)
