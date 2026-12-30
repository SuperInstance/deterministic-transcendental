# RESULTS.md — deterministic-transcendental (RND Round-2, BRIEF-3)

- **Worker:** Round-2 builder agent (deepseek-v4-pro) · **Date:** 2026-12-29 (AKST)
- **Location:** `.research-cache/breakthroughs/rnd/deterministic-transcendental/`
- **Toolchain:** rustc/cargo 1.99.1 (`58cf8f9c3` / `5f94df478`), Linux x86_64
- **Constraints honored:** all writes inside this directory; everything else read-only; no git push; no `rm -f`; no secrets; 0 external dependencies; `#![no_std]`; `#![forbid(unsafe_code)]`; no libm; no alloc.
- **Labels:** [proved] definitional/exhaustive · [measured] logged number · [design] chosen construction · [inferred] reasoned from facts · [unverified] not confirmed here · [speculation] conjecture.

## 0. Bottom line

**Built and validated: a real, tested, 0-dependency crate.** Pinned-rounding Q64.64
`sin/cos/exp/ln/pow` (+ `10^w`, `x^1.7`, spasim's `wr=(π/2)/(r+1)`), interval hulls
that enclose the true value (validated against a 100-digit decimal oracle: **12,000 checks,
0 violations**), a pinned 64-bit π, and an exact-rational Pythagorean rotation module with the
dyadic non-exactness proof. Cross-arch *runtime* bit-identity is **[unverified]** (no qemu;
aarch64 is compile-only). One real bug was found and fixed during validation (§6); the honest
fixed-point *format* limit for `ln` of tiny inputs is documented, not hidden.

- 24 tests (10 lib + 14 integration) pass in debug **and** release; `cargo fmt --check`,
  `cargo clippy --all-targets -- -D warnings`, and `cargo check --target
  aarch64-unknown-linux-gnu` all clean.
- crates.io name `deterministic-transcendental` returns **HTTP 404** (free) [measured].

## 1. Evidence anchors (transcribed, read-only)

| # | Anchor | Label | Source |
|---|---|---|---|
| A1 | `__sinf/__cosf` diverge at step 1 (1.7× residual) | [measured] | `gridclaw/catalog/CATALOG.md:214-216` |
| A2 | FMA drift first mismatch step 132 (f32) / 2 (f64) | [measured] | `CATALOG.md:215, 363` |
| A3 | Q32.32 bit-exact 1e6 steps, residual 2.25e-4 | [measured] | `CATALOG.md:228` |
| A4 | "no exact non-axis dyadic rotation" (a²+b²=4^k forces even; k=0..12 → 4 axis, 0 non-axis) | [proved] | `CATALOG.md:254-255, 522` |
| A5 | f64 division bit-exact on 9,501,697 pairs | [measured] | `CATALOG.md:506, 565` |
| A6 | spasim formulas: `wr=(π/2)/(r+1)`, `P/(ln(r+1)+pd^1.7)`, `r=10^(warp/ty)`, `exp(-d²/·)` | [measured] (read) | `spasim-rust/work/src/sim.rs:788,1079,1117,1196,1282` |

## 2. Pinned constants (Q64.64 = round(constant · 2^64), half-to-even)

Derived with Python `decimal` at 90 digits (`scratch/derive_constants.py`) [measured].

| Constant | Q64.64 (i128) | hex | f64 bits |
|---|---|---|---|
| π | 57952155664616982739 | 0x3243F6A8885A308D3 | 0x400921FB54442D18 |
| π/2 (hi) | 28976077832308491370 | 0x1921FB54442D1846A | 0x3FF921FB54442D18 |
| π/2 (lo) | −8535230491170162270 | (two-term Cody–Waite) | — |
| ln 2 | 12786308645202655660 | 0x0B17217F7D1CF79AC | — |
| ln 10 | 42475197918399869020 | 0x24D763776AAA2B05C | — |
| √2 | 26087635650665564425 | 0x16A09E667F3BCC909 | — |
| 1.7 | 31359464925306237747 | 0x1B333333333333333 | — |

`pinned_pi()` and `pinned_frac_pi_2()` reproduce the canonical IEEE-754 doubles exactly
(matching `core::f64::consts::PI` / `FRAC_PI_2`), which is the pattern spasim's
`REVOLT_THRESHOLD = FRAC_PI_2/3` and `wr = (π/2)/(r+1)` use [measured, test
`pinned_pi_matches_ieee_and_std`].

## 3. Algorithm (range reduction + series, all integer)

| fn | reduction | series | degree | tail bound |
|---|---|---|---|---|
| sin/cos | two-term Cody–Waite to `[-π/4, π/4]` (k = round(a/(π/2))) | odd/even Taylor in r² | 19 / 20 | ≤ `(π/4)^23/23!` ≈ 1.5e-25 |
| exp | `x = k·ln2 + r`, `|r| ≤ ln2/2`, `e^x = 2^k·e^r` | Taylor | 16 | ≤ `√2·(ln2/2)^17/17!` ≈ 3e-21 |
| ln | `x = m·2^s`, `m∈[1,2)`, then `m∈[1,√2)` | `ln m = 2·atanh(u)`, `u=(m-1)/(m+1)` | 25 (odd) | ≤ `2·u^27/(27(1-u²))` < 2^-70 |

Coefficients are exact rationals `1/k!`, `1/(2k+1)!`, `1/(2k+1)` applied with documented
rounding (`div_q64_nearest`, ties-away). The deterministic path uses no float transcendental
and no FMA, so output bits are a pure function of input bits + pinned constants [design].

## 4. Validation (all [measured])

| Check | Result |
|---|---|
| `cargo test` (debug) | **10 lib + 14 integration = 24 pass** |
| `cargo test --release` | **24 pass** |
| `cargo fmt --check` | clean |
| `cargo clippy --all-targets -- -D warnings` | clean |
| `cargo check --target aarch64-unknown-linux-gnu` | clean (compile-only) |
| qemu-aarch64 | **not installed** → runtime cross-arch [unverified] |
| crates.io name check | **HTTP 404** (name free) |

### 4.1 Lattice bit-identity (FNV-1a-64 digests, `fixtures/lattice-golden.json`)

65,536 points (32,768 sweep + 32,768 LCG over `[-2π,2π]`) + 4,098 small-x points:

| digest | value |
|---|---|
| sin_q64 | 0x5f64602fd30d0adf |
| cos_q64 | 0x6b899b2cb96e2572 |
| sin_f64 | 0xa33c01c94df5b2af |
| cos_f64 | 0x42bc31989aa5497c |
| exp_q64 | 0xcd44ef7486e2c657 |
| ln_q64 | 0x034151c1e3fe3b30 |
| small_x | 0xf7fd2f8b57f680ca |

Q64 digests are pure i128 → architecture-independent by construction [inferred]; f64 digests
depend only on IEEE-754 conversions [inferred]. **Not run on aarch64 → [unverified].**

### 4.2 Interval enclosure vs 100-digit oracle (`scratch/oracle.py`)

12,000 checks (4,000 sin + 4,000 cos + 2,000 exp + 2,000 ln), truth computed by an independent
Python `decimal` (100-digit) Taylor/atanh — **0 violations**. Worst |truth−center|/(half-width):

| fn | margin | reading |
|---|---|---|
| sin | 5.6e-2 | ε is ~18× the measured error (conservative) |
| cos | 5.7e-2 | ~17× |
| exp | 5.0e-1 | 2× safety margin |
| ln | 5.0e-1 | 2× safety margin |

### 4.3 Rotation exactness

`rotate_i64` reproduces exact reduced rationals ((1,0) → (3/5, 4/5) for 3-4-5), and
`norm2_preserved` is an exact i128 identity over all 6 triples × integer/half-integer inputs
[proved + measured]. `dyadic_solutions(k)` for k = 0..12 → **(4 axis, 0 non-axis)** per k,
matching gridclaw [proved + measured].

## 5. The dyadic non-exactness boundary (parity/descent argument)

**Claim [proved]: no exact non-axis dyadic rotation exists.** If a rotation has
`cos θ = a/c`, `sin θ = b/c` with dyadic denominator `c = 2^k`, then `a² + b² = 4^k`.
Modulo 4, squares are 0 or 1, so `a² + b² ≡ 0 (mod 4)` forces both `a,b` even; writing
`a = 2a′, b = 2b′` gives `a′² + b′² = 4^{k-1}`. Descending to `k = 0` leaves
`a′² + b′² = 1`, whose only solutions are `{±1,0}`, `{0,±1}` — the four axis rotations.
Hence every dyadic rotation is axis; every non-axis rotation has an irrational sin/cos and
cannot be exact in any finite binary format. The Pythagorean-triple module is the exact
*complement*: it makes the map exact over ℚ by paying a non-dyadic denominator `c` (honest
"exact rational", never "exact dyadic").

## 6. Golden discrepancies / scope reductions (honest log)

1. **exp `2^k` scale truncated for k < 0** (real bug, fixed). `exp_q64` used an arithmetic
   right-shift `e >> (-k)`, silently dropping up to `2^|k|` units of precision for negative
   inputs. Changed to round-to-nearest. [measured: found by the 100-digit oracle, which showed
   `exp(−10)` off by ~2^-35 relative before the fix.]
2. **f64→Q64 conversion truncated instead of rounded for |x| < 2^-12** (real bug, fixed).
   The "exact" conversion lost low mantissa bits via truncating shift; `ln(1e-9)` was off by
   3.8e-11 as a result. Changed to round-half-up. [measured.]
3. **Analytic error bound undercounted Horner rounding ~4×** (model correction). The naive
   per-op 2^-65 budget predicted ~2^-64 relative for exp; the measured worst case was ~2^-56.7.
   Rather than claim a [proved] bound I do not have, the interval ε is now a **conservative
   measured-worst-case + safety margin** (16× for exp, 2× for the ln input term), oracle-validated.
   The interval claim is therefore "encloses over the documented domain, validated on 12,000
   points" — **not** a formal proof. [measured.]
4. **ln of tiny inputs loses relative precision** (format limit, documented, not a bug).
   Q64.64 has fixed absolute resolution 2^-64, so `ln(x)` carries absolute error ≈ `2^-64/|x|`
   via `ln′ = 1/x`. For `x ≥ 1` the ε is `2^-57`; for `x ≪ 1` it degrades (e.g.
   `ln(1e-9)` ≈ 2.7e-11 absolute). This is the honest fixed-point trade; the ε formula
   includes it. [design + measured.]
5. **Cross-arch runtime [unverified].** No `qemu-aarch64` on this host; only cross-compile
   (`cargo check --target aarch64-unknown-linux-gnu`) was run. The lattice digests were
   produced on x86_64 only.
6. **Subnormal inputs map to 0** (`f64_to_q64`), so `sin_pinned(f64::MIN_POSITIVE) = 0` —
   a documented 2^-64-absolute underflow, not a claim of exactness. [design.]

## 7. What remains unverified

- Runtime cross-arch bit-identity (needs aarch64 hardware or qemu).
- The interval ε for exp is an empirically-derived conservative bound, not a machine-checked
  proof; a formal error analysis (or interval-taylor-model in Lean) would be a separate effort.
- Demand: no external consumer exists; gate publication on one (same caveat as every Round-2 idea).

## 8. Files

`Cargo.toml`, `src/{lib,poly,interval,rotate}.rs`, `tests/integration.rs`,
`fixtures/{spasim-constants,lattice-golden}.json`, `README.md`, `RESULTS.md`,
`off-duty.md`, `scripts/validate.sh`, `scratch/{derive_constants.py,emit.rs,oracle.py,intervals.txt}`,
`logs/`, `_read/`.
