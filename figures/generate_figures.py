"""Generate all 6 publication-quality, grayscale-legible vector PDF figures for
'Arithmetic Renormalization of Lovasz Theta: Sudler Products, Multiplicative Wilton Theory,
and Modular Reciprocity'.

All numerical curves are computed directly from the exact Bachoc-Pecher-Thiery evaluator,
exact Sudler products, and the FFT periodic Hilbert transform of the Brjuno function.
"""
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.special import gamma

OUT_DIR = os.path.dirname(os.path.abspath(__file__))

plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "stix",
    "font.size": 9.2,
    "axes.titlesize": 9.6,
    "axes.labelsize": 9.2,
    "legend.fontsize": 7.8,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "axes.linewidth": 0.75,
    "lines.linewidth": 1.2,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

INK = "#282820"
BLUE = "#254c87"
RED = "#ad3d28"
GRAY = "#514f45"
LIGHT = "#cccccc"

K_JUMP = 4.0 * (math.log(2.0 * math.pi) - 0.5772156649015329)


def TB_exact(a, c):
    t = np.arange(a, dtype=np.float64) / a
    s2 = np.sin(np.pi * t) ** 2
    P = np.ones(a, dtype=np.float64)
    for j in range(1, c):
        r = (j * a) // c
        P *= 1.0 - s2 / (math.sin(math.pi * r / a) ** 2)
    return float(np.sum(P)), float(np.mean(P * s2))


def log_S(n, num, den):
    j = np.arange(1, n + 1, dtype=np.float64)
    return float(np.sum(np.log(2.0 * np.abs(np.sin(math.pi * j * num / den)))))


def Lambda(d):
    return float(((2 * math.pi) ** (2 * d)) * (gamma(1 + d) ** 3) / (gamma(1 - d) * gamma(1 + 2 * d)))


def J_exact(a):
    return math.log(Lambda(1.0 / a) / Lambda(-1.0 / a))


def J3_exact(a):
    return J_exact(a) - K_JUMP / a


def M_even(a):
    return 0.5 * math.log((math.pi / a) / math.tan(math.pi / a))


def R_stair(x, K=8000):
    k = np.arange(1, K + 1, dtype=np.float64)
    fl = np.floor(k * x)
    return 2.0 * float(np.exp(np.sum(np.log(1.0 - 2.0 / (fl * (fl + 1.0))))))


def divisor_count(m):
    return sum(1 for d in range(1, m + 1) if m % d == 0)


def fig1_divisor_collapse():
    """Signature figure: (a) E_n(y) -> E(y) = 2(phi_2(0)-phi_2(y)), (b) Fourier spectrum recovering d(m)."""
    ys = np.linspace(0.0, 1.0, 600)
    ks = np.arange(1, 501, dtype=np.float64)[:, None]
    frac = (ks * ys[None, :]) % 1.0
    E_lim = 2.0 * np.sum(frac * (1.0 - frac) / (ks * ks), axis=0)

    rats = sorted(set((s, c) for c in range(2, 21) for s in range(1, c) if math.gcd(s, c) == 1),
                  key=lambda sc: sc[0] / sc[1])
    y_r = np.array([s / c for s, c in rats])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.4, 2.95), gridspec_kw={"width_ratios": [1.25, 1.0]})

    ax1.plot(ys, E_lim, color=INK, lw=1.5, label=r"$E(y)$ (divisor series)", zorder=4)
    styles = [
        (3, LIGHT, ":", "o", 2.3, r"$n=3$"),
        (8, BLUE, "--", "s", 2.3, r"$n=8$"),
        (30, RED, "-.", "^", 2.3, r"$n=30$"),
    ]
    for n, col, ls, mk, ms, lbl in styles:
        vals = [n * (n + s / c - TB_exact(n * c + s, c)[0]) for s, c in rats]
        ax1.plot(y_r, vals, color=col, ls=ls, lw=0.95, marker=mk, ms=ms, markevery=5, label=lbl, zorder=3)
    ax1.axhline(math.pi ** 2 / 18.0, color=GRAY, ls=":", lw=0.85, zorder=1)
    ax1.text(0.03, math.pi ** 2 / 18.0 - 0.055, r"mean $\pi^2/18$", color=GRAY, fontsize=7.8)
    ax1.scatter([0.5], [math.pi ** 2 / 16.0], color=INK, s=18, zorder=5)
    ax1.annotate(r"$E(1/2)=\pi^2/16$", xy=(0.5, math.pi ** 2 / 16.0), xytext=(0.53, 0.72),
                 arrowprops=dict(arrowstyle="->", lw=0.65, color=INK), fontsize=7.8)
    ax1.set_xlabel(r"$y \in [0, 1]$")
    ax1.set_ylabel(r"$E_n(y) = n(n + y - T(n + y))$")
    ax1.set_xlim(0.0, 1.0)
    ax1.set_ylim(0.0, 0.80)
    ax1.set_title("(a) Collapse onto divisor series")
    ax1.legend(frameon=False, loc="lower center", ncol=2)

    # Panel (b): Fourier spectrum pi^2 m^2 |hat{E}_n(m)| recovering integer d(m)
    Ngrid = 64
    n_spec = 25
    En_grid = np.zeros(Ngrid)
    for j in range(1, Ngrid):
        g = math.gcd(j, Ngrid)
        s, c = j // g, Ngrid // g
        En_grid[j] = n_spec * (n_spec + s / c - TB_exact(n_spec * c + s, c)[0])
    Fk = np.fft.rfft(En_grid) / Ngrid
    ms = np.arange(1, 17)
    spec_vals = (math.pi ** 2) * (ms ** 2) * np.abs(Fk[ms])
    d_exact = np.array([divisor_count(int(m)) for m in ms])

    ax2.bar(ms, d_exact, width=0.55, color=LIGHT, edgecolor=GRAY, lw=0.6, label=r"Exact $d(m)$")
    ax2.plot(ms, spec_vals, "o", color=RED, ms=3.8, label=r"$\pi^2 m^2 |\widehat{E}_{25}(m)|$", zorder=4)
    ax2.set_xlabel(r"Frequency $m$")
    ax2.set_ylabel(r"$\pi^2 m^2 |\widehat{E}(m)|$")
    ax2.set_xticks([1, 4, 8, 12, 16])
    ax2.set_ylim(0, 6.8)
    ax2.set_title(r"(b) Fourier spectrum $\to d(m)$")
    ax2.legend(frameon=False, loc="upper left")

    for ax in (ax1, ax2):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig1_divisor_collapse.pdf"))
    plt.close(fig)


def fig2_pentagon_cusps():
    """Pentagon r = 5/2: (a) direct asymmetric cusp graph, (b) log-log exponents 3/5, 7/5 (and 5/7, 9/7 at 7/3)."""
    T0, B0 = TB_exact(5, 2)
    G0 = 4.0 * B0

    # Panel (a): direct T(r) near 5/2
    pts = sorted(set((a, c) for c in range(2, 42) for a in range(int(2.43 * c), int(2.57 * c) + 1)
                     if math.gcd(a, c) == 1 and 2.43 <= a / c <= 2.57),
                 key=lambda ac: ac[0] / ac[1])
    xs_a = np.array([a / c for a, c in pts])
    ys_a = np.array([TB_exact(a, c)[0] for a, c in pts])

    # Panel (b): log-log at 5/2 and 7/3
    hL, dL, hR, dR = [], [], [], []
    for k in range(2, 60):
        pL, bL = 5 * k + 2, 2 * k + 1
        pR, bR = 5 * k - 2, 2 * k - 1
        hL.append(2.5 - pL / bL)
        dL.append(T0 - TB_exact(pL, bL)[0])
        hR.append(pR / bR - 2.5)
        dR.append(TB_exact(pR, bR)[0] - T0)
    hL, dL, hR, dR = map(np.array, (hL, dL, hR, dR))
    hs = np.geomspace(min(hL.min(), hR.min()), max(hL.max(), hR.max()), 120)
    envL = (2.0 / 0.6) * G0 * Lambda(-0.2) * (2.0 * hs) ** 0.6 / 2.0
    envR = (2.0 / 1.4) * G0 * Lambda(+0.2) * (2.0 * hs) ** 1.4 / 2.0

    # Also 7/3 (a=7, exponents 5/7 and 9/7)
    T7, _ = TB_exact(7, 3)
    hL7, dL7, hR7, dR7 = [], [], [], []
    for k in range(2, 35):
        pL, bL = 7 * k - 2, 3 * k - 1  # (7k-2)*3 - 7*(3k-1) = +1 -> right!
        pR, bR = 7 * k + 2, 3 * k + 1  # (7k+2)*3 - 7*(3k+1) = -1 -> left!
        hR7.append(pL / bL - 7.0 / 3.0)
        dR7.append(TB_exact(pL, bL)[0] - T7)
        hL7.append(7.0 / 3.0 - pR / bR)
        dL7.append(T7 - TB_exact(pR, bR)[0])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.4, 2.9))
    ax1.plot(xs_a, ys_a, color=INK, lw=1.2)
    ax1.scatter([2.5], [T0], color=RED, s=26, zorder=5)
    ax1.annotate(r"$(5/2,\sqrt{5})$", xy=(2.5, T0), xytext=(2.512, T0 - 0.032),
                 arrowprops=dict(arrowstyle="->", lw=0.65, color=RED), fontsize=8.0, color=RED)
    ax1.set_xlabel(r"$r$")
    ax1.set_ylabel(r"$T(r)$")
    ax1.set_title(r"(a) Asymmetric kink at $r=5/2$")

    ax2.loglog(hL, dL, "o", color=RED, ms=2.8, label=r"$5/2^-$ ($\propto h^{3/5}$)")
    ax2.loglog(hs, envL, "-", color=RED, lw=0.95)
    ax2.loglog(hR, dR, "s", color=BLUE, ms=2.6, mfc="none", label=r"$5/2^+$ ($\propto h^{7/5}$)")
    ax2.loglog(hs, envR, "--", color=BLUE, lw=0.95)
    ax2.loglog(hL7, dL7, "^", color=GRAY, ms=2.4, label=r"$7/3^-$ ($\propto h^{5/7}$)")
    ax2.loglog(hR7, dR7, "v", color=LIGHT, ms=2.4, label=r"$7/3^+$ ($\propto h^{9/7}$)")
    ax2.set_xlabel(r"Distance $h = |r - a/c|$")
    ax2.set_ylabel(r"$|T(r) - T(a/c)|$")
    ax2.set_title(r"(b) Log-log cusp exponents $1 \pm 2/a$")
    ax2.legend(frameon=False, loc="lower right", fontsize=7.4)

    for ax in (ax1, ax2):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig2_pentagon_cusps.pdf"))
    plt.close(fig)


def fig3_transfer_collapse():
    """(a) Normalized transfer-error collapse -> -pi^2/18*sigma; (b) single-Sudler residual -> +pi^2/36*sigma."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.4, 2.9), sharex=True)
    cases = [
        ((13, 5), GRAY, "o", r"$13/5$"),
        ((34, 13), BLUE, "s", r"$34/13$"),
        ((101, 40), RED, "^", r"$101/40$"),
    ]
    for (a, c), col, mk, lbl in cases:
        _, Ba = TB_exact(a, c)
        inv_c = pow(c, -1, a)
        for sig, ls in [(-1, "-"), (+1, "--")]:
            p0 = (sig * inv_c) % a
            Ds, vG, vS = [], [], []
            for k in (1, 2, 3, 5, 8, 12):
                p = k * a + p0
                b = (p * c - sig) // a
                if p <= 2 * b:
                    continue
                _, Bp = TB_exact(p, b)
                D, d = p / a, sig / a
                pred_G = (a * a * Ba) * Lambda(d) * (D ** (-2 * d))
                vG.append((p * p / a) * (p * p * Bp - pred_G) / pred_G)
                lhs_S = math.exp(log_S(b, a, p) - log_S(c, p, a))
                rhs_S = float(gamma(1 - d)) * ((D / (2.0 * math.pi)) ** d)
                vS.append((p * p / a) * (lhs_S - rhs_S) / rhs_S)
                Ds.append(D)
            ax1.plot(Ds, vG, color=col, ls=ls, marker=mk, ms=3.0, label=lbl if sig == -1 else None)
            ax2.plot(Ds, vS, color=col, ls=ls, marker=mk, ms=3.0, label=lbl if sig == -1 else None)

    cG = math.pi ** 2 / 18.0
    ax1.axhline(+cG, color=INK, ls=":", lw=0.9)
    ax1.axhline(-cG, color=INK, ls=":", lw=0.9)
    ax1.text(11.5, +cG + 0.03, r"$+\pi^2/18$", fontsize=7.8, ha="right")
    ax1.text(11.5, -cG - 0.11, r"$-\pi^2/18$", fontsize=7.8, ha="right")
    ax1.set_xlabel(r"$D = p/a$")
    ax1.set_ylabel(r"$(p^2/a)(\widetilde{G}/\widetilde{G}_{\mathrm{pred}} - 1)$")
    ax1.set_ylim(-0.78, 0.78)
    ax1.set_title(r"(a) Transfer error ($\widetilde{G}$)")
    ax1.legend(frameon=False, loc="center right")

    cS = math.pi ** 2 / 36.0
    ax2.axhline(+cS, color=INK, ls=":", lw=0.9)
    ax2.axhline(-cS, color=INK, ls=":", lw=0.9)
    ax2.text(11.5, +cS + 0.02, r"$+\pi^2/36$", fontsize=7.8, ha="right")
    ax2.text(11.5, -cS - 0.06, r"$-\pi^2/36$", fontsize=7.8, ha="right")
    ax2.set_xlabel(r"$D = p/a$")
    ax2.set_ylabel(r"$(p^2/a)(S_b/S_{\mathrm{pred}} - 1)$")
    ax2.set_ylim(-0.42, 0.42)
    ax2.set_title(r"(b) Single-Sudler reciprocity")

    for ax in (ax1, ax2):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig3_transfer_collapse.pdf"))
    plt.close(fig)


def fig4_theta_vs_staircase():
    """2x2: top row T(x) vs R(x) on [2,3]; bottom row normalized endpoint Peano scaling -> pi^2/8 and pi^2/24."""
    rats = sorted(set((a, c) for c in range(1, 19) for a in range(2 * c, 3 * c + 1) if math.gcd(a, c) == 1),
                  key=lambda ac: ac[0] / ac[1])
    xs_T = np.array([a / c for a, c in rats])
    ys_T = np.array([2.0 if a == 2 * c else TB_exact(a, c)[0] for a, c in rats])

    xs_R = np.linspace(2.002, 2.998, 420)
    ys_R = np.array([R_stair(float(x), K=3000) for x in xs_R])

    ks_end = np.arange(3, 45)
    hs_end = 1.0 / ks_end
    T_scaled = np.array([(TB_exact(2 * int(k) + 1, int(k))[0] - 2.0) / ((1.0 / k) ** 2) for k in ks_end])
    # Exact R((2k+1)/k + 0^+) = (tan(pi/a)/(pi/a)) * Gamma(1+1/a)^2 / Gamma(1+2/a)
    R_scaled = []
    for k in ks_end:
        a = 2 * int(k) + 1
        r_plus = (math.tan(math.pi / a) / (math.pi / a)) * (gamma(1 + 1 / a) ** 2) / gamma(1 + 2 / a)
        R_scaled.append((r_plus - 1.0) / ((1.0 / k) ** 2))
    R_scaled = np.array(R_scaled)

    fig, axes = plt.subplots(2, 2, figsize=(6.4, 4.6))
    hs = np.linspace(0.0, 0.35, 80)

    axes[0, 0].plot(xs_T, ys_T, color=INK, lw=1.2, label=r"$T(x)$ (abs. cont.)")
    axes[0, 0].plot(2.0 + hs, 2.0 + (math.pi ** 2 / 8.0) * hs ** 2, "--", color=RED, lw=0.95, label=r"$2+\frac{\pi^2}{8}h^2$")
    axes[0, 0].set_title(r"(a) Lovász theta $T(x)$ ($h_T \equiv 1$)")
    axes[0, 0].set_ylabel(r"$T(x)$")
    axes[0, 0].legend(frameon=False, loc="upper left")

    axes[0, 1].plot(xs_R, ys_R, color=BLUE, lw=1.2, label=r"$R(x)$ (purely atomic)")
    axes[0, 1].plot(2.0 + hs, 1.0 + (math.pi ** 2 / 24.0) * hs ** 2, "--", color=RED, lw=0.95, label=r"$1+\frac{\pi^2}{24}h^2$")
    axes[0, 1].set_title(r"(b) Sudler staircase $R(x)$ ($h_{\log R}=3/\mu$)")
    axes[0, 1].set_ylabel(r"$R(x)$")
    axes[0, 1].legend(frameon=False, loc="upper left")

    axes[1, 0].plot(hs_end, T_scaled, "o-", color=INK, ms=2.5, lw=0.9)
    axes[1, 0].axhline(math.pi ** 2 / 8.0, color=RED, ls=":", lw=0.95, label=r"$\pi^2/8$")
    axes[1, 0].set_xlabel(r"$h = 1/k$")
    axes[1, 0].set_ylabel(r"$(T(2+h)-2)/h^2$")
    axes[1, 0].set_title(r"(c) Peano scaling of $T$ at $2^+$")
    axes[1, 0].legend(frameon=False, loc="lower left")

    axes[1, 1].plot(hs_end, R_scaled, "s-", color=BLUE, ms=2.5, lw=0.9)
    axes[1, 1].axhline(math.pi ** 2 / 24.0, color=RED, ls=":", lw=0.95, label=r"$\pi^2/24$")
    axes[1, 1].set_xlabel(r"$h = 1/k$")
    axes[1, 1].set_ylabel(r"$(R(2+h^+)-1)/h^2$")
    axes[1, 1].set_title(r"(d) Peano scaling of $R$ at $2^+$ (factor $3$)")
    axes[1, 1].legend(frameon=False, loc="lower left")

    for ax in axes.flat:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig4_theta_vs_staircase.pdf"))
    plt.close(fig)


def build_H_hilb(M=1 << 16):
    def brjuno(x, N=22):
        y = x - math.floor(x)
        B, beta = 0.0, 1.0
        for _ in range(N):
            if y <= 1e-14:
                break
            B += beta * math.log(1.0 / y)
            beta *= y
            inv = 1.0 / y
            y = inv - math.floor(inv)
        return B

    xs = (np.arange(M) + 0.5) / M
    Bvals = np.array([brjuno(float(x)) for x in xs])
    Fk = np.fft.rfft(Bvals)
    Hk = Fk * (-1j)
    Hk[0] = 0.0
    return np.fft.irfft(Hk, n=M), M


def fig5_singularity_subtractions():
    """Four vertically aligned panels: (1) log G, (2) A_Wilton, (3) A_ren (after complex Brjuno), (4) C(x)."""
    Hvals, M = build_H_hilb(1 << 16)
    rats_S3 = sorted([(a / c, J3_exact(a)) for a in range(5, 101) for c in range(1, a)
                      if math.gcd(a, c) == 1 and 2.0 < a / c < 3.0])

    def S3(x):
        return sum(j for r, j in rats_S3 if r < x)

    xs = np.linspace(2.15, 2.95, 180) + 1e-6 * math.sqrt(2.0)
    logG, AW, Aren, Cx = [], [], [], []
    for x in xs:
        a0 = math.floor(x)
        y = x - a0
        p_m1, q_m1 = 1, 0
        p, q = a0, 1
        W, beta = 0.0, 1.0
        k = 0
        while y > 1e-14:
            an = math.floor(1.0 / y)
            pn, qn = an * p + p_m1, an * q + q_m1
            if pn > 450:
                break
            W += ((-1) ** k) * beta * math.log(1.0 / y)
            beta *= y
            y = 1.0 / y - an
            p_m1, q_m1 = p, q
            p, q = pn, qn
            k += 1
        _, B = TB_exact(p, q)
        lg = math.log(q * q * B)
        aw = lg + (2.0 / x) * W
        ht = -float(Hvals[int(round((1.0 / x) * M - 0.5)) % M])
        ar = aw - (K_JUMP / math.pi) * ht
        cc = ar - S3(x)
        logG.append(lg)
        AW.append(aw)
        Aren.append(ar)
        Cx.append(cc)

    fig, axes = plt.subplots(4, 1, figsize=(5.8, 6.0), sharex=True)
    panels = [
        (logG, GRAY, r"$\log G$", r"(1) Raw $\log G(x)$ (Wilton divergences)"),
        (AW, BLUE, r"$A_{\mathrm{Wilton}}$", r"(2) After Wilton subtraction: $A_{\mathrm{Wilton}}(x)$ (jumps $K/a + J_3(a)$)"),
        (Aren, RED, r"$A_{\mathrm{ren}}$", r"(3) After complex Brjuno subtraction: $A_{\mathrm{Wilton}} - \frac{K}{\pi}\widetilde{H}$ (jumps $J_3(a)$)"),
        (Cx, INK, r"$C(x)$", r"(4) After odd-zeta subtraction: $C(x) \in C^0((2,\infty))$"),
    ]
    for ax, (vals, col, ylab, lbl) in zip(axes, panels):
        ax.plot(xs, vals, color=col, lw=1.05, label=lbl)
        for rmark in (7.0 / 3.0, 2.5, 8.0 / 3.0):
            ax.axvline(rmark, color=LIGHT, ls=":", lw=0.8)
        ax.set_ylabel(ylab)
        ax.legend(frameon=False, loc="upper left" if col != INK else "lower left", fontsize=7.6)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    axes[-1].set_xlabel(r"$x \in [2.15, 2.95]$ (vertical dotted lines at $7/3,\, 5/2,\, 8/3$)")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig5_singularity_subtractions.pdf"))
    plt.close(fig)


def fig6_pgl2_continuous_defect():
    """Raw D_{T1} Q_Q vs canonically renormalized continuous D_{T1} Q_* across r = 5/2."""
    rats24 = sorted([(a / c, J3_exact(a)) for a in range(3, 121) for c in range(1, a)
                     if math.gcd(a, c) == 1 and 2.0 < a / c < 4.0])

    def S3_mid(x):
        s = 0.0
        for rv, jv in rats24:
            if rv < x - 1e-12:
                s += jv
            elif abs(rv - x) <= 1e-12:
                s += 0.5 * jv
        return s

    pts = sorted(set((a, c) for c in range(2, 46) for a in range(int(2.42 * c), int(2.58 * c) + 1)
                     if math.gcd(a, c) == 1 and 2.42 < a / c < 2.58),
                 key=lambda ac: ac[0] / ac[1])
    xs, raw_d, star_d = [], [], []
    for a, c in pts:
        x = a / c
        _, Ba = TB_exact(a, c)
        _, Ba1 = TB_exact(a + c, c)
        q0 = x * math.log(c * c * Ba)
        q1 = (x + 1.0) * math.log(c * c * Ba1)
        raw_d.append(q0 - q1)
        qs0 = x * (math.log(c * c * Ba) + M_even(a) - S3_mid(x))
        qs1 = (x + 1.0) * (math.log(c * c * Ba1) + M_even(a + c) - S3_mid(x + 1.0))
        star_d.append(qs0 - qs1)
        xs.append(x)

    xs, raw_d, star_d = map(np.array, (xs, raw_d, star_d))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.2, 2.75), sharex=True)
    ax1.scatter(xs, raw_d, s=7, color=RED, alpha=0.8)
    ax1.axvline(2.5, color=GRAY, ls=":", lw=0.8)
    ax1.set_title(r"(a) Raw $\mathcal{D}_{T_1} Q_{\mathbb{Q}}(r)$ (jump at $5/2$)")
    ax1.set_xlabel(r"$r \in \mathbb{Q}$ near $5/2$")
    ax1.set_ylabel(r"$\mathcal{D}_{T_1} Q_{\mathbb{Q}}$")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    ax2.scatter(xs, star_d, s=7, color=BLUE, alpha=0.8)
    ax2.axvline(2.5, color=GRAY, ls=":", lw=0.8)
    ax2.set_title(r"(b) Normalized $\mathcal{D}_{T_1} Q_*(r)$ (continuous)")
    ax2.set_xlabel(r"$r \in \mathbb{Q}$ near $5/2$")
    ax2.set_ylabel(r"$\mathcal{D}_{T_1} Q_*$")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig6_pgl2_continuous_defect.pdf"))
    plt.close(fig)


if __name__ == "__main__":
    fig1_divisor_collapse()
    fig2_pentagon_cusps()
    fig3_transfer_collapse()
    fig4_theta_vs_staircase()
    fig5_singularity_subtractions()
    fig6_pgl2_continuous_defect()
    print("Generated all 6 upgraded multi-panel vector PDF figures in", OUT_DIR)
