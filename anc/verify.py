#!/usr/bin/env python3
"""Standalone verification suite for:
Unitary-multiplicative-scaling rigidity of the Fourier transform and intrinsic emergence of 2*pi.

Uses only the Python 3 standard library (cmath, math) so that offline container replay
runs with zero external dependencies.
"""
import cmath
import math


def simpson_complex(fn, a, b, n):
    """Composite Simpson's rule (n even) for complex-valued functions."""
    h = (b - a) / n
    acc = fn(a) + fn(b)
    for k in range(1, n):
        w = 4.0 if (k % 2 == 1) else 2.0
        acc += w * fn(a + k * h)
    return acc * (h / 3.0)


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


def main():
    # 1. Modulated Gaussian L^2 norm calibration forcing omega_+ = omega_- = 2*pi:
    for beta in (-1.7, 0.0, 2.3):
        norm2_f = simpson_complex(
            lambda x: abs(cmath.exp(-0.5 * x * x + 1j * beta * x)) ** 2, -10.0, 10.0, 2000
        ).real
        assert abs(norm2_f - math.sqrt(math.pi)) < 1e-13

        for om_p in (1.0, 2.0 * math.pi, 4.5):
            for xi in (-0.4, 0.35, 1.1):
                tf_num = simpson_complex(
                    lambda x: cmath.exp(-0.5 * x * x + 1j * (beta - om_p * xi) * x),
                    -10.0,
                    10.0,
                    2000,
                )
                tf_exact = math.sqrt(2.0 * math.pi) * math.exp(-0.5 * ((om_p * xi - beta) ** 2))
                assert abs(tf_num - tf_exact) < 1e-12

        # At omega_+ = omega_- = 2*pi, ||T f_beta||_2^2 == sqrt(pi) == ||f_beta||_2^2:
        norm2_tf_2pi = simpson_complex(
            lambda xi: 2.0 * math.pi * math.exp(-((2.0 * math.pi * xi - beta) ** 2)),
            -3.0,
            3.0,
            2000,
        ).real
        assert abs(norm2_tf_2pi - math.sqrt(math.pi)) < 1e-13
    print("[PASS] 1. Modulated Gaussian L^2 norm calibration forcing 2*pi verified.")

    # 2. Orientation sign (A4) and Proposition 2.3(1b) fifth-harmonic operator T_5:
    xi_0 = 1.0
    f0 = lambda x: math.exp(-math.pi * x * x)
    f0p = lambda x: -2.0 * math.pi * x * math.exp(-math.pi * x * x)
    v0 = simpson_complex(lambda x: f0(x) * cmath.exp(-2.0 * math.pi * 1j * x * xi_0), -6.0, 6.0, 2000)
    v0p = simpson_complex(lambda x: f0p(x) * cmath.exp(-2.0 * math.pi * 1j * x * xi_0), -6.0, 6.0, 2000)
    assert abs(v0p / v0 - 2.0 * math.pi * 1j * xi_0) < 1e-12
    assert abs((v0p / v0).imag - 2.0 * math.pi) < 1e-12

    t5 = lambda z: (z**5) / (abs(z) ** 4)
    t5_v0 = t5(v0)
    t5_v0p = t5(v0p)
    assert abs(t5_v0p / t5_v0 - 2.0 * math.pi * 1j) < 1e-12

    # Check inner-product failure of T_5 on g = exp(i*pi/4)*f0:
    phase = cmath.exp(0.25j * math.pi)
    assert abs(t5(phase * v0) + phase * t5_v0) < 1e-14
    print("[PASS] 2. Orientation sign (A4) and nonlinear 5th-harmonic operator T_5 verified.")

    # 3. Proposition 2.3(3b): 3-to-1 continuous measure-preserving zigzag operator T_zig
    assert abs(phi_zig_scalar(1.0 / 6.0) - 0.5) < 1e-15
    assert abs(phi_zig_scalar(0.5) - 0.5) < 1e-15
    assert abs(phi_zig_scalar(5.0 / 6.0) - 0.5) < 1e-15

    # Use midpoint quadrature on [-5, 5] with N divisible by 30 (e.g. N = 120000 => dxi = 1/12000)
    # so every 1/3-integer branch interval [k + m/3, k + (m+1)/3] has exact 4000 uniform midpoints!
    n_grid = 120000
    a_g, b_g = -5.0, 5.0
    dxi = (b_g - a_g) / n_grid
    prev_z = phi_zig_scalar(a_g)
    ip_orig = 0.0 + 0.0j
    ip_zig = 0.0 + 0.0j
    for i in range(n_grid):
        xi_m = a_g + (i + 0.5) * dxi
        z_end = phi_zig_scalar(a_g + (i + 1) * dxi)
        assert abs(z_end - prev_z) <= 3.0001 * dxi
        prev_z = z_end

        fh1 = math.exp(-math.pi * ((xi_m - 0.7) ** 2)) * cmath.exp(1j * xi_m)
        fh2 = (1.0 + 2.0j * xi_m) * math.exp(-math.pi * ((xi_m + 0.4) ** 2))
        ip_orig += fh1 * fh2.conjugate() * dxi

        zm = phi_zig_scalar(xi_m)
        tz1 = math.exp(-math.pi * ((zm - 0.7) ** 2)) * cmath.exp(1j * zm)
        tz2 = (1.0 + 2.0j * zm) * math.exp(-math.pi * ((zm + 0.4) ** 2))
        ip_zig += tz1 * tz2.conjugate() * dxi

    assert abs(ip_orig - ip_zig) < 1e-13
    print("[PASS] 3. 3-to-1 continuous measure-preserving zigzag operator T_zig verified.")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
