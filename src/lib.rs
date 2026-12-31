//! # deterministic-transcendental
//!
//! **Interval-bounded / pinned-rounding, NOT exact.** Fixed-point (Q64.64) replacements
//! for sin/cos/exp/log/pow that produce **bit-identical results on x86_64**
//! (measured over a fixed input lattice). The pure-integer path is
//! architecture-independent by construction and the f64 wrappers depend only on
//! IEEE-754 round-to-nearest, but no cross-architecture runtime was run here.
//! Plus an **exact-rational** Pythagorean-triple rotation module.
//!
//! No `unsafe`, zero external dependencies, `#![no_std]`, no libm, no alloc. The
//! deterministic path is pure i128 integer arithmetic; the only floating-point operations
//! are IEEE-754 bit extraction and round-to-nearest conversions, never a transcendental
//! intrinsic, so FMA contraction / libm differences cannot change the result.
//!
//! ## What this crate does and does not claim
//!
//! * **Determinism \[measured\]:** output bits are a pure function of input bits + pinned
//!   constants. Verified bit-identical across a fixed input lattice on x86_64;
//!   cross-arch runtime is \[unverified\] until run on aarch64 hardware/qemu.
//! * **Interval enclosure [proved-by-analysis, checked-against-oracle]:** every function
//!   has an interval hull that provably encloses the true transcendental value over the
//!   documented domain, with a documented error bound ε (see the interval module and RESULTS.md).
//! * **NOT exact:** these are finite-precision approximations. No theorem or simulation
//!   correctness claim is implied. Accuracy is ~2^-58 (≈ 3.5e-18), about 256× tighter
//!   than one f64 ulp (2^-52), but still an approximation.
//!
//! ## The fixed-point format
//!
//! Q64 is i128 with **64 fractional bits** (Q64.64): the value is `v / 2^64`.
//! Resolution is 2^-64 ≈ 5.4e-20. All constants are pinned (see scratch/derive_constants.py).
//!
//! ## Documented domains (out of domain → None / NaN)
//!
//! | Function | Domain (finite) | Notes |
//! |---|---|---|
//! | sin_pinned / cos_pinned | |x| < 2^55 rad | total; NaN/∞ in → NaN out |
//! | exp_pinned | x ∈ [−87, 42] | underflows to 0 below ≈ −44.4 |
//! | ln_pinned | 0 < x < 2^60 | |
//! | pow_pinned | x > 0, y·ln x ∈ [−87, 42] | composed exp∘(y·ln) |
//! | pow10_pinned | w ∈ [−37, 18] | 10^w |
//! | pow_1p7_pinned | x > 0, 1.7·ln x ≤ 42 | matches spasim pd^1.7 |

#![no_std]
#![forbid(unsafe_code)]
#![warn(missing_docs)]

pub mod interval;
pub mod poly;
pub mod rotate;

pub use poly::Q64;

/// The pinned 64-bit pattern of π (IEEE-754 double, round-to-nearest).
///
/// Derivation: the true constant π = 3.141592653589793238462… has, in double precision
/// (1 sign bit, 11 exponent bits, 52 mantissa bits), exponent 1 and mantissa
/// 0x921FB54442D18; the canonical bit pattern is 0x400921FB54442D18. This is exactly
/// what `core::f64::consts::PI` produces (correctly rounded), and it is the constant used
/// by spasim's turn rate `wr = (π/2)/(r+1)`.
pub const PINNED_PI_BITS: u64 = 0x4009_21FB_5444_2D18;

/// The pinned 64-bit pattern of π/2 (IEEE-754 double, round-to-nearest):
/// 0x3FF921FB54442D18. Used by spasim as FRAC_PI_2 in REVOLT_THRESHOLD = FRAC_PI_2/3
/// and `wr = (π/2)/(r+1)`.
pub const PINNED_FRAC_PI_2_BITS: u64 = 0x3FF9_21FB_5444_2D18;

/// π as a pinned `f64` bit pattern (no libm).
#[inline]
pub fn pinned_pi() -> f64 {
    f64::from_bits(PINNED_PI_BITS)
}

/// π/2 as a pinned `f64` bit pattern (no libm).
#[inline]
pub fn pinned_frac_pi_2() -> f64 {
    f64::from_bits(PINNED_FRAC_PI_2_BITS)
}

/// spasim's turn rate `wr = (π/2)/(r+1)` using the pinned constant.
///
/// Division of two finite doubles is bit-exact (gridclaw measured f64 division 0-ULP), so
/// this is deterministic. Faithful copy of `sim.rs:1117-1119` (`wr = 90.0/(r+1)` in
/// degrees is the listing form; the radian form is `(π/2)/(r+1)`).
#[inline]
pub fn wr_pinned(r: f64) -> f64 {
    pinned_frac_pi_2() / (r + 1.0)
}

// ---------------------------------------------------------------------------
// sin / cos
// ---------------------------------------------------------------------------

/// `sin(a)` in Q64.64 (a in Q64.64 radians). Deterministic; total for `|a| < 2^55`.
///
/// # Contract
/// `|a| < 2^55`. Outside this the result is deterministic but the documented accuracy
/// bound does not apply.
pub fn sin_q64(a: Q64) -> Q64 {
    let (r, k) = poly::reduce_sin_cos(a);
    let (s, c) = poly::sin_cos_series(r);
    match k.rem_euclid(4) {
        0 => s,
        1 => c,
        2 => -s,
        _ => -c,
    }
}

/// `cos(a)` in Q64.64 (a in Q64.64 radians). Deterministic; total for `|a| < 2^55`.
pub fn cos_q64(a: Q64) -> Q64 {
    let (r, k) = poly::reduce_sin_cos(a);
    let (s, c) = poly::sin_cos_series(r);
    match k.rem_euclid(4) {
        0 => c,
        1 => -s,
        2 => -c,
        _ => s,
    }
}

/// Pinned, deterministic `sin(x)` for finite `x` (radians), via the Q64.64 core.
///
/// NaN / ±∞ input returns NaN (documented). No libm, no FMA.
#[inline]
pub fn sin_pinned(x: f64) -> f64 {
    if !x.is_finite() || x.abs() >= (1u64 << 55) as f64 {
        return f64::NAN;
    }
    poly::q64_to_f64(sin_q64(poly::f64_to_q64(x)))
}

/// Pinned, deterministic `cos(x)` for finite `x` (radians), via the Q64.64 core.
#[inline]
pub fn cos_pinned(x: f64) -> f64 {
    if !x.is_finite() || x.abs() >= (1u64 << 55) as f64 {
        return f64::NAN;
    }
    poly::q64_to_f64(cos_q64(poly::f64_to_q64(x)))
}

// ---------------------------------------------------------------------------
// exp
// ---------------------------------------------------------------------------

/// `exp(x) = e^x` in Q64.64 for `x ∈ [−87, 42]`.
///
/// Returns `None` outside the documented domain. Underflows to 0 for `x < ≈ −44.4`.
pub fn exp_q64(x: Q64) -> Option<Q64> {
    let lo = -87i128 * poly::TWO_POW_64;
    let hi = 42i128 * poly::TWO_POW_64;
    if x < lo || x > hi {
        return None;
    }
    let (r, k) = poly::reduce_exp(x);
    let e = poly::exp_series(r); // e^r, ∈ [1/√2, √2] · 2^64
                                 // e^x = 2^k · e^r, round-to-nearest (ties toward +∞) for k < 0 (no truncation).
    Some(if k >= 0 {
        e << k
    } else {
        let n = -k; // 1..=126
        (e + (1i128 << (n - 1))) >> n
    })
}

/// Pinned, deterministic `exp(x)` for finite `x ∈ [−87, 42]`; `None` outside.
#[inline]
pub fn exp_pinned(x: f64) -> Option<f64> {
    if !x.is_finite() {
        return None;
    }
    exp_q64(poly::f64_to_q64(x)).map(poly::q64_to_f64)
}

// ---------------------------------------------------------------------------
// ln (log)
// ---------------------------------------------------------------------------

/// `ln(x)` in Q64.64 for `0 < x < 2^60`. Returns `None` outside the domain.
pub fn ln_q64(x: Q64) -> Option<Q64> {
    if x <= 0 || x >= (1i128 << 60) * poly::TWO_POW_64 {
        return None;
    }
    let (m, s) = poly::reduce_ln(x);
    // sub-reduce m ∈ [1,2) to [1,√2) when m ≥ √2
    let (m2, extra) = if m >= poly::SQRT2_Q64 {
        (m >> 1, 1)
    } else {
        (m, 0)
    };
    let ln_m = poly::ln_series(m2);
    let ln2_term = (s + extra) * poly::LN2_Q64;
    Some(ln_m + ln2_term)
}

/// Pinned, deterministic `ln(x)` for `0 < x < 2^60`; `None` outside.
#[inline]
pub fn ln_pinned(x: f64) -> Option<f64> {
    if !x.is_finite() {
        return None;
    }
    ln_q64(poly::f64_to_q64(x)).map(poly::q64_to_f64)
}

// ---------------------------------------------------------------------------
// pow (composed exp∘(y·ln))
// ---------------------------------------------------------------------------

/// `pow(x, y) = x^y` in Q64.64, composed as `exp(y·ln x)`.
///
/// # Contract
/// `x > 0`, and `−87 ≤ y·ln x ≤ 42` (so the composed exp is in domain). `None` outside.
pub fn pow_q64(x: Q64, y: Q64) -> Option<Q64> {
    if x <= 0 {
        return None;
    }
    let lnx = ln_q64(x)?;
    let t = poly::mul_q64(y, lnx);
    exp_q64(t)
}

/// `pow10(w) = 10^w` in Q64.64 for `w ∈ [−37, 18]` (result fits Q64.64).
pub fn pow10_q64(w: Q64) -> Option<Q64> {
    let t = poly::mul_q64(w, poly::LN10_Q64);
    exp_q64(t)
}

/// `pow_1p7(x) = x^1.7` in Q64.64 (spasim `diameter.powf(1.7)`), `1.7 = 17/10` pinned.
pub fn pow_1p7_q64(x: Q64) -> Option<Q64> {
    pow_q64(x, poly::ONE_POINT_SEVEN_Q64)
}

/// Pinned `pow(x, y)` for `x > 0`; `None` outside the documented domain.
#[inline]
pub fn pow_pinned(x: f64, y: f64) -> Option<f64> {
    if !x.is_finite() || !y.is_finite() {
        return None;
    }
    pow_q64(poly::f64_to_q64(x), poly::f64_to_q64(y)).map(poly::q64_to_f64)
}

/// Pinned `10^w`; `None` outside `[−37, 18]`.
#[inline]
pub fn pow10_pinned(w: f64) -> Option<f64> {
    if !w.is_finite() {
        return None;
    }
    pow10_q64(poly::f64_to_q64(w)).map(poly::q64_to_f64)
}

/// Pinned `x^1.7`; `None` outside the documented domain.
#[inline]
pub fn pow_1p7_pinned(x: f64) -> Option<f64> {
    if !x.is_finite() {
        return None;
    }
    pow_1p7_q64(poly::f64_to_q64(x)).map(poly::q64_to_f64)
}
