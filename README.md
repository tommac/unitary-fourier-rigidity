# Unitary–multiplicative–scaling rigidity of the Fourier transform and intrinsic emergence of $2\pi$

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25181808.svg)](https://doi.org/10.5281/zenodo.25181808)

## Abstract

Two-way algebra-duality theorems of Alesker, Artstein-Avidan, Faifman, and Milman (2008, 2010) classify bijections on $\mathcal{S}(\mathbb{R}^d)$ exchanging convolution and pointwise multiplication up to unimodular coordinate maps and complex conjugation (leaving four operators $\mathcal{F}, \mathcal{F}^{-1}, f \mapsto \mathcal{F}\bar{f}, f \mapsto \mathcal{F}^{-1}\bar{f}$ in dimension one unless $\mathbb{C}$-linearity is assumed, as in K\"onig and Milman 2024), while one-way convolution-multiplicative maps admit proper frequency warpings with zero-evaluation loci (Jaming 2010) unless translation or differentiation multipliers insert $e^{-2\pi i a\xi}$ directly into the axioms (Cooper 1970, Krukowski 2024). We prove an operator rigidity theorem for an arbitrary mapping $T : \mathcal{S}(\mathbb{R}) \to C^0(\mathbb{R}; \mathbb{C}) \cap L^2(\mathbb{R}; \mathbb{C})$, assuming no linearity, continuity, injectivity, surjectivity, or distributional extension a priori: relative to unweighted Lebesgue measure and unweighted convolution, $T$ preserves the sesquilinear $L^2$ inner product, satisfies $T(f * g) = Tf \cdot Tg$, and obeys positive dilation covariance ($T(D_\lambda f)(\xi) = \lambda^{-1} Tf(\xi/\lambda)$, $\lambda > 0$) if and only if $T \in \{\mathcal{F}, \mathcal{F}^{-1}\}$ with frequency constant $\pm 2\pi$; adjoining $\operatorname{Im}(T(f_0')(\xi_0) / Tf_0(\xi_0)) > 0$ at one $\xi_0 > 0$ uniquely selects $T = \mathcal{F}$. Neither $2\pi$ nor complex exponentials appear in the axioms; $\pm 2\pi$ is calibrated by modulated-Gaussian norm preservation (shifting to $\pm 2\pi a$ under codomain measure $a\,d\xi$). Explicit counterexamples—including $T_{\mathrm{conj}}(f) = \mathcal{F}\bar{f}$, $T_5(f) = (\mathcal{F}f)^5 |\mathcal{F}f|^{-4}$, and a three-to-one measure-preserving zigzag operator—prove the independence of every axiom.

## What was done

- Unoriented +-2*pi classification and oriented characterization on S(R) (Theorem 2.1 & Corollary 2.2): an arbitrary mapping T : S(R) -> C^0(R; C) cap L^2(R; C) (assuming no linearity, continuity, injectivity, surjectivity, or distributional extension a priori) preserves the sesquilinear L^2 inner product, satisfies one-way convolution multiplicativity T(f * g) = Tf . Tg, and obeys positive dilation covariance T(D_lambda f)(xi) = lambda^(-1) Tf(xi / lambda) if and only if T in {F, F^(-1)} with frequency constant +-2*pi (relative to unweighted Lebesgue measures dx, dxi and unweighted convolution; scaling a dxi shifts omega_+- = +-2*pi*a), and adjoining Im(T(f_0')(xi_0)/Tf_0(xi_0)) > 0 at one point xi_0 > 0 uniquely selects T = F.
- Elementary self-contained proof without Gelfand theory or Pontryagin duality (Sections 3-4): straightens the frequency coordinate separately on (0, infty) and (-infty, 0) via positive dilations without presupposing orientation, rules out opposite-sign ray folding via modulated Gaussians exp(-x^2/2 + i beta x), determines |omega_+| = |omega_-| = 2*pi, and proves Parseval's identity and Gaussian normalization from scratch.
- Axiom independence and sharpness (Proposition 2.4): separates sesquilinear inner-product preservation from L^2 norm preservation via both the conjugate-linear operator T_conj(f) = F(conj(f)) (which also satisfies two-way algebra duality and (A4) on real Gaussians) and the nonlinear fifth-harmonic phase-winding operator T_5(f) = (F f)^5 / |F f|^4, alongside a three-to-one continuous measure-preserving zigzag operator T_zig with explicit dilation-failure witness (xi, lambda) = (1/2, 3).

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (10 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking 2x2 modulated-Gaussian linear-system uniqueness of (omega_+, omega_-) and opposite-sign ray-folding failure, L^2 inner-product failure of both T_conj and T_5 against norm preservation, and exact Q-rational branch-Jacobian summation plus explicit dilation-covariance failure at (xi, lambda) = (1/2, 3) for T_zig. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026unitaryfourier,
  author = {Maciejewski, Tom},
  title  = {Unitary–multiplicative–scaling rigidity of the {Fourier} transform and intrinsic emergence of $2\pi$},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.25181808},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
