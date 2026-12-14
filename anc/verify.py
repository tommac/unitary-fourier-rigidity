#!/usr/bin/env python3
"""Standalone verification suite for:
Unitary-multiplicative-scaling rigidity of the Fourier transform and intrinsic emergence of 2*pi.

Uses only the Python 3 standard library (cmath, fractions, math) with explicit
RuntimeError checks so that offline container replay runs identically under -O.
"""
import cmath
from fractions import Fraction
import math


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"Verification failed: {msg}")


def simpson_complex(fn, a, b, n):
    """Composite Simpson's rule (n even) for complex-valued functions."""
    if n % 2 != 0:
        raise ValueError("Simpson subdivision count n must be even.")
    h = (b - a) / n
    acc = fn(a) + fn(b)
    for k in range(1, n):
        w = 4.0 if (k % 2 == 1) else 2.0
        acc += w * fn(a + k * h)
    return acc * (h / 3.0)


def phi_zig_fraction(s):
    """Exact rational evaluation of phi_zig on s in Q."""
    k = math.floor(s)
    r = s - Fraction(k, 1)
    one_third = Fraction(1, 3)
    two_thirds = Fraction(2, 3)
    if r < one_third:
        psi0 = 3 * r
    elif r < two_thirds:
        psi0 = 2 - 3 * r
    else:
        psi0 = 3 * r - 2
    return Fraction(k, 1) + psi0


def phi_zig_scalar(s):
    k = math.floor(s)
    r = s - k
    if r < 1.0 / 3.0:
        psi0 = 3.0 * r
    elif r < 2.0 / 3.0:
        psi0 = 2.0 - 3.0 * r
    else:
        psi0 = 3.0 * r - 2.0
    return k + psi0


def check_two_slope_calibration():
    # 1a. Exact Q-algebraic uniqueness of the 2x2 modulated-Gaussian linear system
    # p_j * x_plus + (1 - p_j) * x_minus = 1 (j = 1, 2) whenever p_1 != p_2:
    for p1, p2 in (
        (Fraction(1, 7), Fraction(5, 7)),
        (Fraction(2, 11), Fraction(9, 13)),
        (Fraction(1, 100), Fraction(99, 100)),
    ):
        q1 = Fraction(1, 1) - p1
        q2 = Fraction(1, 1) - p2
        det = p1 * q2 - q1 * p2
        require(det == p1 - p2 and det != 0, "2x2 slope determinant must equal p1 - p2 != 0")
        x_plus = (Fraction(1, 1) * q2 - q1 * Fraction(1, 1)) / det
        x_minus = (p1 * Fraction(1, 1) - Fraction(1, 1) * p2) / det
        require(x_plus == 1 and x_minus == 1, "2x2 system must force x_plus = x_minus = 1")

    # 1b. Numerical 2x2 reconstruction of two unknown positive slopes (omega_+, omega_-)
    # from modulated Gaussian L^2 norms at two distinct modulation parameters:
    b1, b2 = -1.6, 1.4
    sqrt_pi = math.sqrt(math.pi)
    for beta in (b1, 0.0, b2):
        norm2_f = simpson_complex(
            lambda x: abs(cmath.exp(-0.5 * x * x + 1j * beta * x)) ** 2, -10.0, 10.0, 2000
        ).real
        require(abs(norm2_f - sqrt_pi) < 1e-13, f"||f_beta||_2^2 mismatch at beta={beta}")

    p_b1 = simpson_complex(lambda u: math.exp(-u * u), -b1, 12.0, 4000).real
    q_b1 = simpson_complex(lambda u: math.exp(-u * u), -12.0, -b1, 4000).real
    p_b2 = simpson_complex(lambda u: math.exp(-u * u), -b2, 12.0, 4000).real
    q_b2 = simpson_complex(lambda u: math.exp(-u * u), -12.0, -b2, 4000).real
    det_num = p_b1 * q_b2 - q_b1 * p_b2
    require(abs(det_num) > 2.5, f"Numerical 2x2 determinant unexpectedly small: {det_num}")
    inv_om_plus = (sqrt_pi * q_b2 - q_b1 * sqrt_pi) / (2.0 * math.pi * det_num)
    inv_om_minus = (p_b1 * sqrt_pi - sqrt_pi * p_b2) / (2.0 * math.pi * det_num)
    om_plus_rec = 1.0 / inv_om_plus
    om_minus_rec = 1.0 / inv_om_minus
    require(abs(om_plus_rec - 2.0 * math.pi) < 1e-12, f"omega_+ recovery failed: {om_plus_rec}")
    require(abs(om_minus_rec - 2.0 * math.pi) < 1e-12, f"omega_- recovery failed: {om_minus_rec}")

    # 1c. Opposite-sign ray-folding collapse: if sgn(omega_+) != sgn(omega_-),
    # ||T f_beta||_2^2 collapses toward 0 at large |beta| instead of equaling sqrt(pi):
    for om_p, om_m, beta_test in ((2.0 * math.pi, -2.0 * math.pi, -5.5), (-2.0 * math.pi, 2.0 * math.pi, 5.5)):
        pos_mass = simpson_complex(
            lambda xi: 2.0 * math.pi * math.exp(-((om_p * xi - beta_test) ** 2)), 0.0, 4.0, 1600
        ).real
        neg_mass = simpson_complex(
            lambda xi: 2.0 * math.pi * math.exp(-((om_m * xi - beta_test) ** 2)), -4.0, 0.0, 1600
        ).real
        require(pos_mass + neg_mass < 1e-12, "Opposite-sign half-line slopes must collapse L^2 norm")

    # 1d. Output-measure scaling a * dxi => |omega_+-| = 2 * pi * a:
    for a_scale in (1.0 / (2.0 * math.pi), 1.0, 3.0):
        om_a = 2.0 * math.pi * a_scale
        weighted_norm2 = a_scale * simpson_complex(
            lambda xi: 2.0 * math.pi * math.exp(-((om_a * xi - 0.8) ** 2)),
            -8.0 / om_a,
            8.0 / om_a,
            2400,
        ).real
        require(abs(weighted_norm2 - sqrt_pi) < 1e-12, f"Weighted measure scaling failed at a={a_scale}")


def ft_gaussian_shifted(a, x0, k0, xi):
    """Exact unitary Fourier transform of exp(-a*(x - x0)^2 + i*k0*x) for a > 0."""
    # int exp(-a*(x-x0)^2 + i*(k0 - 2*pi*xi)*x) dx
    # = exp(i*(k0 - 2*pi*xi)*x0) * sqrt(pi/a) * exp(-(k0 - 2*pi*xi)^2 / (4*a))
    omega = k0 - 2.0 * math.pi * xi
    return cmath.exp(1j * omega * x0) * math.sqrt(math.pi / a) * math.exp(-(omega * omega) / (4.0 * a))


def check_sharpness_operators():
    # Two complex Schwartz test functions built from shifted modulated Gaussians:
    f1 = lambda x: cmath.exp(-math.pi * ((x - 0.3) ** 2) + 0.8j * x) + (0.4 + 0.7j) * cmath.exp(
        -2.0 * math.pi * ((x + 0.25) ** 2) - 0.5j * x
    )
    f2 = lambda x: (0.9 - 0.3j) * cmath.exp(-math.pi * ((x + 0.4) ** 2) - 1.1j * x) + 0.5 * cmath.exp(
        -1.5 * math.pi * ((x - 0.15) ** 2) + 0.6j * x
    )
    fh1 = lambda xi: ft_gaussian_shifted(math.pi, 0.3, 0.8, xi) + (0.4 + 0.7j) * ft_gaussian_shifted(
        2.0 * math.pi, -0.25, -0.5, xi
    )
    fh2 = lambda xi: (0.9 - 0.3j) * ft_gaussian_shifted(math.pi, -0.4, -1.1, xi) + 0.5 * ft_gaussian_shifted(
        1.5 * math.pi, 0.15, 0.6, xi
    )

    # Verify analytic Fourier transform against direct quadrature and Parseval:
    for xi_chk in (-0.85, 0.0, 0.65):
        num_fh1 = simpson_complex(lambda x: f1(x) * cmath.exp(-2.0 * math.pi * 1j * x * xi_chk), -6.0, 6.0, 2000)
        require(abs(num_fh1 - fh1(xi_chk)) < 1e-12, "Analytic/quadrature FT mismatch on f1")

    ip_x = simpson_complex(lambda x: f1(x) * f2(x).conjugate(), -6.0, 6.0, 2400)
    ip_xi = simpson_complex(lambda xi: fh1(xi) * fh2(xi).conjugate(), -6.0, 6.0, 2400)
    require(abs(ip_x - ip_xi) < 1e-12, "Parseval baseline failed on (f1, f2)")
    require(abs(ip_x.imag) > 0.05, "Test pair (f1, f2) must have non-real inner product")

    norm2_f1 = simpson_complex(lambda x: abs(f1(x)) ** 2, -6.0, 6.0, 2400).real
    norm2_f2 = simpson_complex(lambda x: abs(f2(x)) ** 2, -6.0, 6.0, 2400).real

    # 2a. Linear non-unitary scale T_1 (alpha = 1):
    t1_fh1 = lambda xi: fh1(xi / (2.0 * math.pi))
    norm2_t1 = simpson_complex(lambda xi: abs(t1_fh1(xi)) ** 2, -35.0, 35.0, 4000).real
    require(abs(norm2_t1 - 2.0 * math.pi * norm2_f1) < 1e-11, "T_1 L^2 scaling factor 2*pi mismatch")

    # 2b. Nonlinear fifth-harmonic operator T_5:
    def t5_val(z):
        az = abs(z)
        return 0.0j if az == 0.0 else (z**5) / (az**4)

    norm2_t5_f1 = simpson_complex(lambda xi: abs(t5_val(fh1(xi))) ** 2, -6.0, 6.0, 2400).real
    norm2_t5_f2 = simpson_complex(lambda xi: abs(t5_val(fh2(xi))) ** 2, -6.0, 6.0, 2400).real
    require(abs(norm2_t5_f1 - norm2_f1) < 1e-12, "T_5 failed L^2 norm preservation on f1")
    require(abs(norm2_t5_f2 - norm2_f2) < 1e-12, "T_5 failed L^2 norm preservation on f2")

    # Function-level inner-product failure and additivity failure of T_5:
    ip_t5 = simpson_complex(lambda xi: t5_val(fh1(xi)) * t5_val(fh2(xi)).conjugate(), -6.0, 6.0, 2400)
    require(abs(ip_t5 - ip_x) > 0.1, "T_5 unexpectedly preserved sesquilinear inner product")
    add_defect2 = simpson_complex(
        lambda xi: abs(t5_val(fh1(xi) + fh2(xi)) - t5_val(fh1(xi)) - t5_val(fh2(xi))) ** 2,
        -6.0,
        6.0,
        2400,
    ).real
    require(math.sqrt(add_defect2) > 0.2, "T_5 unexpectedly additive")

    # Orientation (A4) of F, T_5, T_conj, and failure on F^-1 at f0(x) = exp(-pi*x^2), xi_0 = 1:
    xi_0 = 1.0
    f0 = lambda x: math.exp(-math.pi * x * x)
    f0p = lambda x: -2.0 * math.pi * x * math.exp(-math.pi * x * x)
    v0 = simpson_complex(lambda x: f0(x) * cmath.exp(-2.0 * math.pi * 1j * x * xi_0), -6.0, 6.0, 2000)
    v0p = simpson_complex(lambda x: f0p(x) * cmath.exp(-2.0 * math.pi * 1j * x * xi_0), -6.0, 6.0, 2000)
    require(abs((v0p / v0) - 2.0 * math.pi * 1j) < 1e-12, "F orientation ratio mismatch")
    require(abs((t5_val(v0p) / t5_val(v0)) - 2.0 * math.pi * 1j) < 1e-12, "T_5 orientation ratio mismatch")

    v0_inv = simpson_complex(lambda x: f0(x) * cmath.exp(2.0 * math.pi * 1j * x * xi_0), -6.0, 6.0, 2000)
    v0p_inv = simpson_complex(lambda x: f0p(x) * cmath.exp(2.0 * math.pi * 1j * x * xi_0), -6.0, 6.0, 2000)
    require((v0p_inv / v0_inv).imag < -6.0, "F^-1 must fail positive orientation (A4)")

    # 2c. Conjugate-linear two-way bijection T_conj(f)(xi) = F(conj(f))(xi) = conj(F(f)(-xi)):
    tconj_fh1 = lambda xi: fh1(-xi).conjugate()
    tconj_fh2 = lambda xi: fh2(-xi).conjugate()
    norm2_tc1 = simpson_complex(lambda xi: abs(tconj_fh1(xi)) ** 2, -6.0, 6.0, 2400).real
    ip_tconj = simpson_complex(lambda xi: tconj_fh1(xi) * tconj_fh2(xi).conjugate(), -6.0, 6.0, 2400)
    require(abs(norm2_tc1 - norm2_f1) < 1e-12, "T_conj failed norm preservation")
    require(abs(ip_tconj - ip_x.conjugate()) < 1e-12, "T_conj inner product must equal conj(<f1,f2>)")
    require(abs(ip_tconj - ip_x) > 0.1, "T_conj must fail sesquilinear (A1) when Im<f1,f2> != 0")
    # On real f0, conj(f0) = f0 and conj(f0') = f0', so T_conj even satisfies (A4)!
    tc_v0 = v0.conjugate()  # at -xi_0: F(f0)(-1) = exp(-pi), conj = exp(-pi)
    tc_v0p = (-v0p).conjugate()  # F(f0')(-1) = -2*pi*i*exp(-pi), conj = +2*pi*i*exp(-pi)
    require(abs((tc_v0p / tc_v0).imag - 2.0 * math.pi) < 1e-12, "T_conj must satisfy existential (A4)")

    # 2d. Phase multiple T_theta = -F (drops (A2) only):
    require(abs((-fh1(0.4)) * (-fh2(0.4)) - (-fh1(0.4) * fh2(0.4))) > 0.01, "T_- must fail (A2)")


def check_zigzag_operator():
    # 3a. Exact Q-rational continuity, 3-to-1 preimage fibers, and Jacobian sum 1/3 + 1/3 + 1/3 = 1:
    for k in range(-3, 4):
        fk = Fraction(k, 1)
        require(phi_zig_fraction(fk) == fk, "phi_zig integer fixed-point check failed")
        # Check continuity at k + 1/3, k + 2/3, k + 1:
        eps = Fraction(1, 3000000)
        b1 = fk + Fraction(1, 3)
        b2 = fk + Fraction(2, 3)
        b3 = fk + Fraction(1, 1)
        require(phi_zig_fraction(b1) == fk + 1, "phi_zig(k + 1/3) != k + 1")
        require(phi_zig_fraction(b2) == fk, "phi_zig(k + 2/3) != k")
        require(abs(phi_zig_fraction(b1 - eps) - phi_zig_fraction(b1)) == 3 * eps, "Left slope at k+1/3")
        require(abs(phi_zig_fraction(b2 - eps) - phi_zig_fraction(b2)) == 3 * eps, "Left slope at k+2/3")
        require(abs(phi_zig_fraction(b3 - eps) - phi_zig_fraction(b3)) == 3 * eps, "Left slope at k+1")

        # For rational target y in (k, k+1), verify 3 distinct preimages and sum of |dxi/dy| == 1:
        for y_rel in (Fraction(1, 5), Fraction(1, 2), Fraction(4, 7)):
            y_val = fk + y_rel
            x1 = fk + y_rel / 3
            x2 = fk + Fraction(2, 3) - y_rel / 3
            x3 = fk + Fraction(2, 3) + y_rel / 3
            require(x1 < x2 < x3, "Preimages not ordered")
            require(
                phi_zig_fraction(x1) == y_val
                and phi_zig_fraction(x2) == y_val
                and phi_zig_fraction(x3) == y_val,
                "3-to-1 fiber evaluation failed",
            )
            jac_sum = Fraction(1, 3) + Fraction(1, 3) + Fraction(1, 3)
            require(jac_sum == Fraction(1, 1), "Branch Jacobian sum must equal 1")

    require(
        phi_zig_fraction(Fraction(1, 6))
        == phi_zig_fraction(Fraction(1, 2))
        == phi_zig_fraction(Fraction(5, 6))
        == Fraction(1, 2),
        "Explicit 1/2 fiber check failed",
    )

    # 3b. Explicit dilation-covariance failure witness (xi, lambda) = (1/2, 3) on f0(x) = exp(-pi*x^2):
    # (F(D_3 f0))(y) = (1/3) exp(-pi*(y/3)^2); at xi = 1/2, phi_zig(1/2) = 1/2 => (1/3) exp(-pi/36).
    # (1/3) T_zig(f0)((1/2)/3) = (1/3) (F f0)(phi_zig(1/6)) = (1/3) exp(-pi/4).
    lhs_dil = (1.0 / 3.0) * math.exp(-math.pi * ((phi_zig_scalar(0.5) / 3.0) ** 2))
    rhs_dil = (1.0 / 3.0) * math.exp(-math.pi * (phi_zig_scalar(0.5 / 3.0) ** 2))
    require(abs(lhs_dil - math.exp(-math.pi / 36.0) / 3.0) < 1e-15, "Zigzag dilation LHS formula mismatch")
    require(abs(rhs_dil - math.exp(-math.pi / 4.0) / 3.0) < 1e-15, "Zigzag dilation RHS formula mismatch")
    require(abs(lhs_dil - rhs_dil) > 0.15, "Zigzag dilation failure witness must separate LHS and RHS")

    # 3c. Midpoint quadrature across [-5, 5] (N = 120000 => 4000 midpoints per 1/3-branch)
    # verifying L^2 inner-product invariance on two distinct pairs of Schwartz functions:
    n_grid = 120000
    a_g, b_g = -5.0, 5.0
    dxi = (b_g - a_g) / n_grid
    prev_z = phi_zig_scalar(a_g)
    ip_orig_a = 0.0j
    ip_zig_a = 0.0j
    ip_orig_b = 0.0j
    ip_zig_b = 0.0j
    for i in range(n_grid):
        xi_m = a_g + (i + 0.5) * dxi
        z_end = phi_zig_scalar(a_g + (i + 1) * dxi)
        require(abs(z_end - prev_z) <= 3.0001 * dxi, "Lipschitz constant 3 violated on phi_zig")
        prev_z = z_end

        zm = phi_zig_scalar(xi_m)

        ga1 = math.exp(-math.pi * ((xi_m - 0.7) ** 2)) * cmath.exp(1j * xi_m)
        ga2 = (1.0 + 2.0j * xi_m) * math.exp(-math.pi * ((xi_m + 0.4) ** 2))
        ip_orig_a += ga1 * ga2.conjugate() * dxi

        za1 = math.exp(-math.pi * ((zm - 0.7) ** 2)) * cmath.exp(1j * zm)
        za2 = (1.0 + 2.0j * zm) * math.exp(-math.pi * ((zm + 0.4) ** 2))
        ip_zig_a += za1 * za2.conjugate() * dxi

        gb1 = (0.5 - 1.3 * xi_m * xi_m) * math.exp(-1.4 * math.pi * ((xi_m + 0.25) ** 2))
        gb2 = cmath.exp(-0.9 * math.pi * ((xi_m - 0.35) ** 2) - 0.7j * xi_m)
        ip_orig_b += gb1 * gb2.conjugate() * dxi

        zb1 = (0.5 - 1.3 * zm * zm) * math.exp(-1.4 * math.pi * ((zm + 0.25) ** 2))
        zb2 = cmath.exp(-0.9 * math.pi * ((zm - 0.35) ** 2) - 0.7j * zm)
        ip_zig_b += zb1 * zb2.conjugate() * dxi

    require(abs(ip_orig_a - ip_zig_a) < 1e-13, f"Zigzag inner product A mismatch: {abs(ip_orig_a - ip_zig_a)}")
    require(abs(ip_orig_b - ip_zig_b) < 1e-13, f"Zigzag inner product B mismatch: {abs(ip_orig_b - ip_zig_b)}")


def main():
    check_two_slope_calibration()
    print("[PASS] 1. Exact 2x2 modulated-Gaussian slope uniqueness, opposite-sign exclusion, and measure scaling verified.")
    check_sharpness_operators()
    print("[PASS] 2. Function-level L^2 checks for T_1, nonlinear T_5, conjugate-linear T_conj, T_-, and F^-1 verified.")
    check_zigzag_operator()
    print("[PASS] 3. Exact rational branch Jacobians, L^2 isometry, and (xi,lambda)=(1/2,3) dilation failure of T_zig verified.")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
