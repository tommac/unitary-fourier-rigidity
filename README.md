# Unitary–multiplicative–scaling rigidity of the Fourier transform and intrinsic emergence of $2\pi$

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24912266.svg)](https://doi.org/10.5281/zenodo.24912266)

## Abstract

Theorems of Alesker, Artstein-Avidan, Faifman, and Milman (2008, 2010) and K\"onig and Milman (2024) characterize the Euclidean Fourier transform up to a coordinate sign or unimodular matrix by assuming a bijection on the Schwartz space $\mathcal{S}(\mathbb{R}^d)$ that exchanges both convolution with pointwise multiplication and pointwise multiplication with convolution; meanwhile, one-way convolution-to-product theorems (Jaming 2010, Krukowski 2024) either leave an arbitrary continuous frequency-warping ambiguity $Tf = \hat{f} \circ \phi$ or build the exponential character $e^{-2\pi i a \xi}$ into translation or differentiation axioms. We prove an operator rigidity theorem for an arbitrary mapping $T : \mathcal{S}(\mathbb{R}) \to C^0(\mathbb{R}; \mathbb{C}) \cap L^2(\mathbb{R}; \mathbb{C})$, assuming neither linearity, continuity, injectivity, surjectivity, nor distributional extension a priori: $T$ preserves the $L^2$ inner product, satisfies $T(f * g) = Tf \cdot Tg$, is covariant under positive dilations ($T(D_\lambda f)(\xi) = \lambda^{-1} Tf(\xi/\lambda)$ for $\lambda > 0$), and satisfies $\operatorname{Im}(T(f_0')(\xi_0) / Tf_0(\xi_0)) > 0$ at one point $\xi_0 > 0$ if and only if $T = \mathcal{F}$ is the unitary Fourier transform with kernel $e^{-2\pi i x \xi}$. Neither $2\pi$ nor complex exponentials appear in the axioms; $2\pi$ emerges intrinsically from calibrating $L^2$ norm preservation against convolution and dilation on modulated Gaussians. All proofs are elementary and self-contained, and explicit counterexamples—including a nonlinear operator $T_5(f) = \hat{f}^5 / |\hat{f}|^4$ and a three-to-one continuous measure-preserving zigzag operator—prove the independence of every axiom.

## What was done

- Non-linear, non-bijective operator characterization of the unitary Fourier transform (Theorem 2.1): an arbitrary set-theoretic mapping T : S(R) -> C^0(R; C) cap L^2(R; C) preserves the L^2 inner product, satisfies one-way convolution multiplicativity T(f * g) = Tf . Tg, obeys positive dilation covariance T(D_lambda f)(xi) = lambda^(-1) Tf(xi / lambda), and has Im(T(f_0')(xi_0)/Tf_0(xi_0)) > 0 at a single test point xi_0 > 0 if and only if T = F with kernel exp(-2 pi i x xi).
- Intrinsic emergence of 2*pi without Gelfand theory or Pontryagin duality (Sections 3-4): straightens the frequency coordinate separately on (0, infty) and (-infty, 0) via positive dilations and calibrates L^2 norm preservation against modulated Gaussians exp(-x^2/2 + i beta x) as beta -> +-infty to force omega_+ = omega_- = 2*pi, proving Parseval's identity and Gaussian normalization from scratch.
- Sharpness and independence of every axiom (Proposition 2.3): constructs a nonlinear fifth-harmonic phase-winding operator T_5(f) = (F f)^5 / |F f|^4 showing L^2 norm preservation cannot replace inner-product preservation, alongside a three-to-one continuous Lebesgue-measure-preserving zigzag operator T_zig showing dilation covariance cannot be omitted.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (9 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; ~1 second) checking modulated Gaussian L^2 norm calibration of 2*pi, chiral orientation and inner-product failure of T_5, and 3-to-1 continuous measure-preserving inner-product invariance of T_zig. |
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
  doi    = {10.5281/zenodo.24912266},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
