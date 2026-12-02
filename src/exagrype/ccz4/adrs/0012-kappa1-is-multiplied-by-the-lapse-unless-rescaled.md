# ADR 0012: kappa1 is multiplied by the lapse unless it is rescaled

Status: proposed
Date: 2026-12-02

## Context

The damping coefficient kappa1 damps Theta, the trace K and Ghat, and through Ghat the vector
b of the Gamma driver. The literature writes these terms in two ways:

- **alpha kappa1, the covariant form.** Alic et al. 2012 (arXiv:1106.2254, Eqs. 17-19),
  Dumbser et al. 2018 (arXiv:1707.09910, Eqs. 12f-h) and the ExaGRyPE paper
  (arXiv:2406.11626, Eqs. 56-58) print it.
- **kappa1, the rescaled form.** Alic, Kastaun and Rezzolla 2013 (arXiv:1307.7391,
  Sec. III F, Eq. 27) replace kappa1 by kappa1/alpha.
  - Reason: singularity-avoiding slicings drive the lapse to zero, which switches the damping
    off exactly where the violations are largest.
  - Effect: with kappa3 = 1, black holes develop an exponentially growing mode with the
    covariant form, and none with the rescaled one.
  - Cost: the damping terms are only spatially covariant.
- Radia et al. 2021 (arXiv:2112.10567) print alpha kappa1 but use kappa1 in their code
  (footnote 7), as it "allows stable evolution of BHs with kappa3=1".

The kernels of `exagrype::ccz4` used kappa1 without the lapse, with the comment "k1 is already
lapse-rescaled". The ExaGRyPE paper does not mention this. A setup with a lapse other than
one could hence not reproduce the equations the papers print, e.g. the cosmological runs of
the scalar-tensor work in harmonic slicing.

## Decision

- The integer switch `CCZ4k1Rescaled` selects the form. 0 multiplies kappa1 with the lapse
  (alpha kappa1). 1 takes kappa1 as it is.
  - The kernels compute the coefficient once and use it in the three equations.
  - With 1, they perform the same operations as before.
- The default is 0, the form of the papers.
- The black hole setups set 1, as they did implicitly before:
  - `benchmarks/exagrype/single-black-hole/single-black-hole.py`;
  - tutorials 522 and 523 and their illustration scripts.
- `CCZ4k1Rescaled` is a switch like `CCZ4b` and `CCZ4s` (ADR 0001): an integer, 0 or 1.
- The scalar-tensor kernel will follow the same switch in its fourth damped equation (K_Phi).

## Consequences

- **Default runs change.** Every run which keeps the default and has a lapse other than one
  changes beyond rounding, as its damping is now weighted by the lapse. For the gauge wave
  (lapse between 0.95 and 1.05), the change is too small to show up in the reference
  table of gauge-wave.py (see the validation below).
- **Black hole setups do not change.** They set 1, i.e. their results are bit-wise the same
  as before.
- **Scripts written before this change** run with the new default unless they set the switch.
  This matters for black holes, which need 1 for kappa3 = 1.

## How the change was validated

- With `CCZ4k1Rescaled=1`, the harness of ADR 0009 yields output which is byte-identical to the
  one before the change, for all switch combinations.
- `exagrype::ccz4::tests::ConstraintDampingTest` evaluates the source for kappa1 and for zero,
  on a perturbed spacetime with a lapse of 0.6. It checks two things:
  - with 1, kappa1 changes the right-hand sides of Theta, Ghat, b and K, and nothing else;
  - with 0, it changes them by exactly alpha times as much, in both formulations.

  A kernel which ignores the switch fails the test.
- Python unit tests: the default, the emitted constant, and the rejection of values other
  than 0 and 1.
- Single black hole (integration-study.py with fv and rk4fd4, AMR 0 and 1, sequential, one
  tree), which sets 1: the last snapshots are bit-wise identical to the ones before the
  change.
- Gauge wave convergence study with the default 0 (fv, rk1fd4 to rk4fd4, both
  formulations, h = 1/9, 1/27, 1/81):
  - The errors of the lapse change by at most 4e-5 (first order) and 6.2e-4 (second
    order) relative to the ones with kappa1.
  - The reference table of gauge-wave.py (first order, three digits) and all orders (two
    decimals) are unchanged, and all schemes reach their expected orders.
- `benchmarks/exagrype/fo_vs_so` with the default: both tables on top of fo_vs_so.py
  (differences per unknown at 27^3, errors at 27^3 and 81^3) are unchanged in their two
  printed digits.
- The scalar-field gauge wave (rk4fd4, inner additive coupling) runs to its end time with
  the default.
