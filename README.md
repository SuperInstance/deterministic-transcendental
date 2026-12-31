# deterministic-transcendental

**Interval-bounded / pinned-rounding, NOT exact — no theorem or simulation correctness
claim.** 0-dependency, `#![no_std]`, `#![forbid(unsafe_code)]` fixed-point replacements
for `sin`/`cos`/`exp`/`log`/`pow` that produce **bit-identical results on x86_64**
(measured over a fixed input lattice). The pure-integer path is architecture-independent
by construction and the `f64` wrappers depend only on IEEE-754 round-to-nearest, but
no cross-architecture runtime was run here — that check is still open. Plus an
**exact-rational** Pythagorean-triple rotation module.

This is a Round-2 R&D crate (v0.1.2). It exists so that deterministic simulations
(spasim's motion/turn/phasor formulas, gridclaw's cells) can stop depending on libm's
`sin`/`cos`/`exp`/`log`, which gridclaw measured to diverge at step 1 (`__sinf/__cosf`
1.7× residual) and which FMA contraction drifts at f64 step 2.

```toml
[dependencies]
deterministic-transcendental = "0.1"
```

Docs: <https://docs.rs/deterministic-transcendental>.

## The one sentence you must not misread

**Every transcendental here is an *approximation*.** The crate guarantees *determinism*
(same bits everywhere) and *enclosure* (an interval that contains the true value), not
*exactness*. Nothing here proves or reproduces any theorem, and no simulation that uses it
becomes correct by using it. If you need exact angles, use the rotation module's rationals;
if you need exact real arithmetic, this crate is the wrong tool.

## Format and rounding contract

- **Q64.64** fixed point: `Q64 = i128`, value = `v / 2^64`, resolution `2^-64 ≈ 5.4e-20`.
- Pinned constants (`PI_Q64`, `FRAC_PI_2_Q64` + Cody–Waite low word, `LN2_Q64`,
  `LN10_Q64`, `SQRT2_Q64`, `ONE_POINT_SEVEN_Q64`) — see `scratch/derive_constants.py`.
- The deterministic path is **pure integer arithmetic**; the only float ops are IEEE-754
  bit extraction and round-to-nearest conversions (`f64_to_q64` / `q64_to_f64`). No libm
  transcendental, no FMA. Rounding rules are fixed and documented in `src/poly.rs`.

## Public API

| Function | Fixed-point core | f64 wrapper | Interval hull |
|---|---|---|---|
| sin / cos | `sin_q64` / `cos_q64` | `sin_pinned` / `cos_pinned` | `sin_interval` / `cos_interval` (+ `_q64`) |
| exp | `exp_q64` | `exp_pinned` | `exp_interval` (+ `_q64`) |
| ln (log) | `ln_q64` | `ln_pinned` | `ln_interval` (+ `_q64`) |
| pow | `pow_q64` | `pow_pinned` | `pow_interval` |
| 10^w / x^1.7 | `pow10_q64` / `pow_1p7_q64` | `pow10_pinned` / `pow_1p7_pinned` | — |
| π, π/2 | `pinned_pi()` / `pinned_frac_pi_2()` (bits `0x400921FB54442D18` / `0x3FF921FB54442D18`) | | |
| turn rate | `wr_pinned(r) = (π/2)/(r+1)` (spasim `sim.rs:1117`) | | |
| rotation | `rotate_i64` / `rotate_half` / `Rational` / `PythagTriple` / `dyadic_solutions` | | |

## Documented domains (out of domain → `None` / `NaN`)

| Function | Domain | Out-of-domain |
|---|---|---|
| `sin_pinned`/`cos_pinned` | `|x| < 2^55` rad | NaN (incl. NaN/∞ input) |
| `exp_pinned` | `x ∈ [−87, 42]` | None (underflows to 0 below ≈ −44.4) |
| `ln_pinned` | `0 < x < 2^60` | None |
| `pow_pinned` | `x > 0`, `y·ln x ∈ [−87, 42]` | None |
| `pow10_pinned` | `w ∈ [−37, 18]` | None |
| `pow_1p7_pinned` | `x > 0`, `1.7·ln x ≤ 42` | None |

## Accuracy (documented ε; fixed-point limits)

Absolute output error bounds, validated against a 100-digit decimal oracle (12,000 checks,
0 violations):

| Function | ε | Notes |
|---|---|---|
| sin / cos | ≤ `2^-57` absolute | interval Q64 width ≤ `2^-56` |
| exp | ≤ `2^-54` **relative** | interval width scales with result magnitude |
| ln | ≤ `2^-57 + 2^-64/|x|` absolute | the `2^-64/|x|` term is the Q64.64 input-quantization limit (`ln' = 1/x`); dominates for `x ≪ 1` |
| pow | composed exp∘(y·ln) | relative bound ≈ `2^-54 + |y|·(2^-57 + 2^-64/x)` |

The f64 interval hulls are rounded **outward** and are therefore quantized to ~2–4 ulp; the
tighter Q64.64 interval is exposed via the `*_interval_q64` functions. The `ln` term is a
*format limit*, not a bug: Q64.64 has fixed absolute resolution, so a tiny input carries
fewer significant bits (e.g. `ln(1e-9)` is accurate to ~2.7e-11, worse than libm's ~2e-15,
because `1e-9` itself has only ~34 fractional bits in Q64.64).

## Determinism

Output bits are a pure function of input bits + pinned constants. Verified:

- fixed-input lattice of **65,536** points + a **4,098**-point small-x lattice produce
  pinned FNV-1a-64 digests (see `fixtures/lattice-golden.json`); the Q64 digests are
  pure i128 arithmetic and are architecture-independent by construction [proved-by-design],
  the f64 digests depend only on IEEE-754 round-to-nearest [inferred].
- **Cross-arch runtime is [unverified]**: `cargo check --target aarch64-unknown-linux-gnu`
  passes, but `qemu-aarch64` is not installed here, so the digests were not *run* on aarch64.

## Rotation (exact rational) and the dyadic boundary

`rotate_i64((x,y), triple)` applies `(a/c, b/c)` rotation exactly as reduced rationals
(for triples 3-4-5, 5-12-13, 8-15-17, 7-24-25, 20-21-29, 9-40-41); norm² is preserved as an
exact integer identity [proved]. **No exact non-axis *dyadic* rotation exists**: if
`a² + b² = 4^k`, mod-4 parity forces `a,b` both even, descending to the four axis
solutions — so only axis rotations are dyadic, and every non-axis rotation is non-exact in
binary. (`dyadic_solutions(k)` reproduces gridclaw's k = 0..12 enumeration: 4 axis, 0 non-axis.)

## Quickstart

```rust
use deterministic_transcendental::*;
let s = sin_pinned(1.0);              // deterministic f64, no libm
let iv = interval::sin_interval(1.0); // [lo, hi] enclosing true sin(1.0)
let r = rotate::rotate_i64(1, 0, rotate::T_3_4_5); // (3/5, 4/5) exactly
```

`scripts/validate.sh` runs fmt/clippy/test(debug+release)/aarch64-check/oracle/crates.io.

## Labels

[proved] definitional/exhaustive · [measured] logged output · [design] chosen construction ·
[inferred] reasoned from facts · [unverified] not confirmed here · [speculation] conjecture.
See `RESULTS.md` for the full evidence ledger and every discrepancy/scope reduction.
