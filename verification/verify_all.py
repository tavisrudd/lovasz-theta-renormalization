"""Self-contained numerical verification suite for
'Arithmetic Renormalization of Lovasz Theta: Sudler Products, Multiplicative Wilton Theory,
and Modular Reciprocity'.

Verifies:
1. Exact first-order Fourier identity A_k, universal 2*pi*k/a bound, exact Sudler formula for B(a/c),
   and duplication/Euler-reflection identities for Lambda(delta).
2. Uniform O(a/p^2) Farey transfer for G_tilde(a/c) = a^2 B(a/c) and exact single-Sudler reciprocity
   S_b(e^{2pi i a/p}) / S_c(e^{2pi i p/a}) = Gamma(1-d)*(D/(2pi))^d*(1 + O(a/p^2)).
3. Exact finite staircase formula R_Q(a/c) and globally continuous PGL_2(Z) defect for Q_* across 5/2.
4. Uniform Farey secant-slope identity across Farey pairs.
5. Two-step Gauss-map contraction y*G(y) < 1/2, odd-cycle x -> 2+ identity, and large-n divisor limit.
"""
import math
import numpy as np
from scipy.special import gamma

K_JUMP = 4.0 * (math.log(2.0 * math.pi) - 0.5772156649015329)


def Lambda(d):
    return float(((2 * math.pi) ** (2 * d)) * (gamma(1 + d) ** 3) / (gamma(1 - d) * gamma(1 + 2 * d)))


def J_exact(a):
    return math.log(Lambda(1.0 / a) / Lambda(-1.0 / a))


def J3_exact(a):
    return J_exact(a) - K_JUMP / a


def M_even(a):
    return 0.5 * math.log((math.pi / a) / math.tan(math.pi / a))


def TB_and_Fk(a, c):
    t = np.arange(a, dtype=np.float64) / a
    s2 = np.sin(np.pi * t) ** 2
    P = np.ones(a, dtype=np.float64)
    for j in range(1, c):
        r = (j * a) // c
        P *= 1.0 - s2 / (math.sin(math.pi * r / a) ** 2)
    Fk = np.real(np.fft.rfft(P * s2)) / a
    return float(np.sum(P)), float(Fk[0]), Fk


def log_S(n, num, den):
    j = np.arange(1, n + 1, dtype=np.float64)
    return float(np.sum(np.log(2.0 * np.abs(np.sin(math.pi * j * num / den)))))


def check_cyclotomic_and_transfer():
    # 1. Exact A_k, 2*pi*k/a bound, Sudler B(a/c), and Euler-reflection midpoint identity
    for a, c in [(5, 2), (7, 3), (13, 5), (34, 13), (81, 40)]:
        _, B, Fk = TB_and_Fk(a, c)
        inv_c = pow(c, -1, a)
        for sig, p0 in [(-1, (-inv_c) % a), (+1, inv_c % a)]:
            p = a + p0
            th, eps = math.pi * p / a, math.pi * sig / a
            for k in range(1, c + 1):
                Ak = Fk[k] * math.sin(k * th)
                rhs = -math.tan(eps) * math.cos(k * th) * (B + 2.0 * float(np.sum(Fk[1:k])) + Fk[k])
                assert abs(Ak - rhs) < 1e-12
                assert abs(Ak / B) <= 2.0 * k * math.sin(math.pi / a) + 1e-12
        # Exact Sudler formula for B(a/c)
        B_sud = (math.sin(math.pi / a) ** 2 / math.cos(math.pi / a)) * math.exp(log_S(2 * c, inv_c, a) - 4.0 * log_S(c, inv_c, a))
        assert abs(B - B_sud) / B < 1e-11
        # Exact R_Q(a/c)
        r_sud = math.exp(log_S(2 * c, inv_c, a) - 2.0 * log_S(c, inv_c, a))
        s1 = math.sin(math.pi / a) ** 2
        r_prod = 2.0 * math.cos(math.pi / a)
        for j in range(1, c):
            r_prod *= 1.0 - s1 / (math.sin(math.pi * j * inv_c / a) ** 2)
        assert abs(r_sud - r_prod) < 1e-12
        # Euler reflection Lambda(d)*Lambda(-d) = pi*d*cot(pi*d)
        d = 1.0 / a
        assert abs(Lambda(d) * Lambda(-d) - math.pi * d / math.tan(math.pi * d)) < 1e-13

    # 2. Uniform O(a/p^2) transfer & single-Sudler reciprocity
    max_gt, max_s = 0.0, 0.0
    for a, c in [(13, 5), (34, 13), (81, 40), (101, 40)]:
        _, Ba, _ = TB_and_Fk(a, c)
        inv_c = pow(c, -1, a)
        for sig in (-1, +1):
            p0 = (sig * inv_c) % a
            for k in (1, 5):
                p = k * a + p0
                b = (p * c - sig) // a
                if p <= 2 * b:
                    continue
                _, Bp, _ = TB_and_Fk(p, b)
                D, d = p / a, sig / a
                pred_gt = (a * a * Ba) * Lambda(d) * (D ** (-2 * d))
                max_gt = max(max_gt, abs((p * p / a) * (p * p * Bp - pred_gt) / pred_gt))
                lhs_s = math.exp(log_S(b, a, p) - log_S(c, p, a))
                rhs_s = float(gamma(1 - d)) * ((D / (2.0 * math.pi)) ** d)
                max_s = max(max_s, abs((p * p / a) * (lhs_s - rhs_s) / rhs_s))
    assert max_gt < 0.8 and max_s < 0.4
    print(f"[PASS] Cyclotomic, O(a/p^2) transfer (max={max_gt:.4f}), single-Sudler reciprocity (max={max_s:.4f})")


def check_secant_wilton_and_pgl2():
    # Secant slope
    max_p_rel = 0.0
    for a, c in [(13, 5), (34, 13), (81, 40), (101, 40)]:
        Ta, _, _ = TB_and_Fk(a, c)
        inv_c = pow(c, -1, a)
        for sig in (-1, +1):
            p0 = (sig * inv_c) % a
            for k in (1, 3):
                p = k * a + p0
                b = (p * c - sig) // a
                if p <= 2 * b:
                    continue
                Tp, Bp, _ = TB_and_Fk(p, b)
                slope = (Tp - Ta) / (p / b - a / c)
                pred = (2.0 / (1.0 + 2.0 * sig / a)) * (b * b * Bp)
                max_p_rel = max(max_p_rel, p * abs(slope - pred) / pred)
    assert max_p_rel < 1.5

    # Continuous Q_* translation defect across 5/2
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

    def Q_star(a, c):
        x = a / c
        return x * (math.log(c * c * TB_and_Fk(a, c)[1]) + M_even(a) - S3_mid(x))

    at = Q_star(5, 2) - Q_star(7, 2)
    left = Q_star(62, 25) - Q_star(87, 25)
    right = Q_star(103, 41) - Q_star(144, 41)
    assert abs(left - at) < 0.01 and abs(right - at) < 0.01
    print(f"[PASS] Secant slope (max |p*rel|={max_p_rel:.4f}) & continuous Q_* defect at 5/2 (L={left:.4f}, at={at:.4f}, R={right:.4f})")


def check_ac_and_limits():
    # Two-step Gauss contraction
    ys = np.linspace(1e-6, 1.0 - 1e-6, 100000)
    assert float(np.max(ys * ((1.0 / ys) - np.floor(1.0 / ys)))) <= 0.5 + 1e-12
    # x -> 2+ exact odd-cycle identity
    for k in (10, 50, 100):
        T, _, _ = TB_and_Fk(2 * k + 1, k)
        assert abs(T - (1.0 + 1.0 / math.cos(math.pi / (2 * k + 1)))) < 1e-13
    # Large-n divisor scaling limit
    for s, c in [(1, 2), (1, 3), (2, 5), (21, 34)]:
        n = 100
        En = n * (n + s / c - TB_and_Fk(n * c + s, c)[0])
        E_lim = (math.pi ** 2 / (c * c)) * sum((((j * s) % c) / c) * (1.0 - ((j * s) % c) / c) / (math.sin(math.pi * j / c) ** 2) for j in range(1, c))
        assert abs(En - E_lim) < 0.01
    print("[PASS] Gauss contraction, x -> 2+ odd-cycle identity (< 1e-13), and large-n divisor limit (< 0.01 at n=100)")


if __name__ == "__main__":
    check_cyclotomic_and_transfer()
    check_secant_wilton_and_pgl2()
    check_ac_and_limits()
    print("ALL VERIFICATION CHECKS PASSED.")
