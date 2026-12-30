# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

Evidence labels used throughout: [proved] definitional/exhaustive · [measured] logged
output · [design] chosen construction · [inferred] reasoned from facts · [unverified] not
confirmed here · [speculation] conjecture.

## [0.1.1] - 2026-12-30

### Changed
- Metadata only: add `repository` (GitHub) and `homepage` (crates.io) links; no code changes.

## [0.1.0] - 2026-12-29

Initial release. **Interval-bounded / pinned-rounding, NOT exact transcendentals.**

### Added

- **Q64.64 fixed-point transcendental cores** (pinned rounding, pure `i128` arithmetic,
  no libm, no FMA): `sin_q64`, `cos_q64`, `exp_q64`, `ln_q64`, `pow_q64`,
  `pow10_q64`, `pow_1p7_q64` (plus the `*_pinned` `f64` wrappers). [design]
- **Interval hulls** (`sin_interval`, `cos_interval`, `exp_interval`, `ln_interval`,
  `pow_interval`, and the tighter `*_interval_q64` variants) that enclose the true value
  over each documented domain, with conservative ε bounds. [design]
- **Pinned constants**: `pinned_pi()`, `pinned_frac_pi_2()` (bit patterns matching IEEE-754
  doubles), `wr_pinned(r) = (π/2)/(r+1)`, and the Q64.64 constants π, ln 2, ln 10, √2, 1.7.
- **Exact-rational Pythagorean-triple rotation module** (`rotate_i64`, `rotate_half`,
  `Rational`, `PythagTriple`, `dyadic_solutions`): the map is exact over the rationals
  and preserves `norm²` as an exact integer identity. [proved]
- **No dependencies**: zero external crates; `#![no_std]`, `#![forbid(unsafe_code)]`,
  no `alloc`. [proved from manifest/source]
- **Tests**: 24 tests (10 library unit + 14 integration) pass in debug and release. [measured]
- **Oracle validation**: 12,000 interval-enclosure checks (4,000 sin + 4,000 cos + 2,000 exp
  + 2,000 ln) against an independent 100-digit Python `decimal` oracle — 0 enclosure
  violations. [measured]
- **Bit-identity digests**: pinned FNV-1a-64 golden digests over a 65,536-point lattice and a
  4,098-point small-x lattice; reproduced on x86_64 by the test suite. [measured]

### Known limits

- **Interval-bounded, NOT exact.** These are finite-precision approximations; the guarantee
  is determinism plus an enclosing interval, not exactness. No theorem or simulation
  correctness claim is implied. [design]
- **Cross-architecture runtime bit-identity is [unverified]**: `cargo check` for
  `aarch64-unknown-linux-gnu` passes, but no `qemu-aarch64` was available to run the
  digests, so the tests were run on x86_64 only. [unverified]
- **Interval ε bounds are conservative and oracle-validated, not machine-checked proofs**
  (the analytic bound for `exp` undercounts Horner rounding; the published ε is an
  empirical worst case plus safety margin). [measured + design]
- **`ln` of tiny inputs loses relative precision** (Q64.64 format limit: absolute error
  ≈ `2^-64/|x|` through `ln′ = 1/x`); this is documented, not hidden. [design + measured]
- **No exact non-axis dyadic rotation exists**: if `a² + b² = 4^k`, mod-4 parity forces
  `a, b` even, descending to the four axis solutions; only axis rotations are dyadic, so
  every non-axis rotation is inexact in binary. The exact-rational module pays a non-dyadic
  denominator `c` instead. [proved]
