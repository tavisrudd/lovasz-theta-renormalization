# Verification Guide — Arithmetic Renormalization of Lovász Theta

All theorems in `main.tex` are proved analytically in the text. The computational artifacts in this directory provide independent numerical checks of the exact algebraic identities, uniform transfer bounds, jump cancellations, and limiting profiles, and regenerate all six vector figures in `figures/`.

## Replay Commands

1. **Run all numerical verification checks:**
   ```bash
   uv run --with numpy --with scipy python3 verification/verify_all.py
   ```
2. **Regenerate all six vector PDF figures:**
   ```bash
   uv run --with numpy --with scipy --with matplotlib python3 figures/generate_figures.py
   ```
3. **Build the PDF from clean source:**
   ```bash
   make pdf
   ```

## Trust Boundary

- **Proved in the text:** Theorems 1.1–1.8 and all supporting lemmas/corollaries in Sections 2–7.
- **Imported by citation:** Bachoc–Pêcher–Thiéry (2013) trigonometric formula; Ivanov (2006) continuity of $T$; `cycle-power-cusps` (2026) rational cusp asymptotics and Theorem `thm:profile` ($T(q) = q - D_0(q)/q + O(q^{-2})$); Marmi–Moussa–Yoccoz (2001) boundary jumps of the complex Brjuno function; Balazard–Martin (2013) derivative of $\varphi_2$; Yampolsky (2026) Turing-degree classification of $W(\{x\})$.
- **Trusted floating-point checks (illustrative & sanity verification, not used in proofs):** `verification/verify_all.py` and `figures/generate_figures.py` (Python 3 with NumPy/SciPy/Matplotlib, deterministic).
