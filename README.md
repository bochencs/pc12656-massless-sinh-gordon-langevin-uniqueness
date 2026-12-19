# PC-12656: Unique Invariant Law of the Full-Plane Massless Sinh–Gordon Langevin Dynamics

This repository contains a complete, self-contained affirmative resolution of both parts of OpenRSI Physics Commons problem **PC-12656** (*Unique invariant law of the full-plane massless sinh–Gordon Langevin dynamics*).

## Main Theorem

For every interaction strength $\mu > 0$ and every parameter $0 < b^2 < 1/2$, consider the two-dimensional full-plane massless sinh–Gordon stochastic quantization (Langevin) dynamics with diffusion $\Delta/(2\pi)$ and state-dependent spatial Wick exponential drift (Eq. (1) of `PROOF.md`, specifying continuous tempered paths whose positive spatial Wick measures enter via ordinary time integration).

1. **Uniqueness without moment or symmetry assumptions:** Every solution of Eq. (1) having a constant one-time marginal distribution has the **same** marginal law—without imposing any moment bound, spatial translation invariance, entropy bound, or absolute continuity assumption on a competing probability measure.
2. **Exact identification with the zero-Dirichlet Gibbs measure:** A stationary full-plane comparison process constructed with matched finite-volume normalization proves that this unique invariant law coincides with the infinite-volume zero-Dirichlet exhaustion Gibbs measure of the massless Euclidean sinh–Gordon field, and Section 8 constructs the corresponding Markov transition semigroup on the Borel domain of admissible initial fields.

## Key Proof Ideas

1. **Shared-noise heat-potential trace comparison:** Coupling any competing constant-marginal solution with the stationary reference process under the same space-time white noise, a heat-potential trace argument recovers the singular spatial Wick traces from the equation and shows that the positive and negative parts of the difference are subcaloric with killing by one of the reference Wick exponentials.
2. **Averaged exponential killing from the static spectral gap:** Combining the static log-Sobolev / spectral-gap input of the infinite-volume Gibbs measure with a positive-mean estimate from constant shifts and an integrable spatial resolvent yields uniform exponential decay after averaging over the reference process, forcing the competing marginal to coincide with the zero-Dirichlet exhaustion Gibbs law.

## Verification

```sh
python3 -I -B verify_pc12656.py
sh check_lean.sh
```
