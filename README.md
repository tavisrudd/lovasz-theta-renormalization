# Arithmetic Renormalization of Lovász Theta: Sudler Products, Multiplicative Wilton Theory, and Modular Reciprocity

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25539194-blue.svg)](https://doi.org/10.5281/zenodo.25539194) · Originally published 2026-12-22 ([10.5281/zenodo.25539195](https://doi.org/10.5281/zenodo.25539195))

**Tavis Rudd** · December 2026 · [Read the paper (PDF)](https://tavisrudd.github.io/lovasz-theta-renormalization/main.pdf)

## Overview

We prove a global arithmetic regularity theory for the continuous extension $T:[2,\infty)\to[2,\infty)$ of the Lovász theta number of cycle powers, $T(a/c)=\vartheta(C_a^{c-1})$. Although $T$ exhibits dense asymmetric power-law cusps $h^{1\mp 2/a}$ at every rational $a/c>2$, $T$ is a nonlinear multiplicative deformation of Balazard–Martin's divisor Fourier series $\varphi_2$, whose regularity is governed by continued-fraction renormalization. We establish a uniform $O(a/p^2)$ Farey-neighbor transfer theorem for $\widetilde{G}(a/c)=a^2 B(a/c)$ and an explicit uniform single-Sudler reciprocity law $S_b(e^{2\pi ia/p})/S_c(e^{2\pi ip/a})=\Gamma(1-\delta)(D/(2\pi))^\delta(1+O(a/p^2))$, derive a multiplicative Wilton decomposition and complex Brjuno second renormalization with a globally continuous residual $C\in C^0((2,\infty))$, construct a canonically normalized invariant $Q_*$ with globally continuous $\mathrm{PGL}_2(\mathbf{Z})$ transformation defects, classify arbitrary-approach differentiability of $T$ completely (including asymmetric super-Liouville obstructions), prove bi-absolute continuity on $[2,\infty)$ with sharp two-sided Sobolev thresholds and pointwise scaling exponent $1$ at every irrational, analyze the complementary purely atomic Sudler staircase $R(x)$ ($h_{\log R}=3/\mu$, $\dim_H=2\alpha/3$), and transfer Yampolsky's classification to show that the finite derivatives $T'(x)$ at computable inputs realize every Turing degree $\mathbf{d}\le\mathbf{0}'$ on every open interval.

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
