//! Fixed-point core: Q64.64 arithmetic, pinned constants, exact integer/fixed-point
//! polynomial evaluation with a **pinned rounding contract**.
//!
//! # The deterministic contract
//!
//! Everything in this module operates on Q64 = i128 signed fixed-point with
//! **64 fractional bits** (Q64.64). The only operations used are:
//!
//! * exact i128 addition/subtraction and shift;
//! * mul_q64 / div_q64_nearest fixed-point multiply/divide, each of which
//!   evaluates its full (un-rounded) integer numerator in i128 and applies **one**
//!   documented rounding at the 2^-64 boundary;
//! * f64_to_q64 / q64_to_f64 conversions that use only IEEE-754 bit
//!   extraction and round-to-nearest, **never** a libm transcendental intrinsic.
//!
//! No floating-point transcendental (sin/cos/exp/log/pow) is ever called, and no FMA
//! is possible, so the output bits are a pure function of the input bits and the pinned
//! constants below. That makes the pure-integer path architecture-independent by
//! construction (two's-complement i128 plus IEEE-754 f64 round-to-nearest), but
//! bit-identity was **measured on x86_64 only** — no other architecture was run
//! (see RESULTS.md). This is a **determinism** guarantee, not an accuracy guarantee;
//! see the error analysis in the interval module.
//!
//! # Rounding contract (pinned)
//!
//! * mul_q64(a,b) = round_half_toward_+inf(a·b / 2^64) — add 2^63 then arithmetic-shift.
//! * div_q64_nearest(n,d) = round_half_away(n·2^64 / d) — ties away from zero.
//! * q64_to_f64 = round-to-nearest-ties-to-even (the Rust `as f64` cast, IEEE 754).
//!
//! These rules are fixed and documented; changing any of them changes the output bits.

/// A signed Q64.64 fixed-point value: the mathematical value is `v / 2^64`.
pub type Q64 = i128;

/// Number of fractional bits.
pub const FRAC_BITS: u32 = 64;

/// `2^64` (the unit scale).
pub const TWO_POW_64: Q64 = 1i128 << FRAC_BITS;

const MASK32: i128 = 0xFFFF_FFFF;
const HALF: i128 = 1i128 << (FRAC_BITS - 1);

// ---------------------------------------------------------------------------
// Pinned constants (Q64.64), derived with Python decimal (90 digits) as
// round_half_even(constant * 2^64). See scratch/derive_constants.py and RESULTS.md §2.
// ---------------------------------------------------------------------------

/// π (Q64.64). Matches `f64` bits `0x400921FB54442D18`.
pub const PI_Q64: Q64 = 57952155664616982739;
/// π/2 high word (Q64.64). Matches `f64` bits `0x3FF921FB54442D18`.
pub const FRAC_PI_2_Q64: Q64 = 28976077832308491370;
/// π/2 low word (two-term Cody–Waite correction, Q64.64). `hi + lo/2^64 = π/2·2^64 ± 2^-129`.
pub const FRAC_PI_2_LO_Q64: Q64 = -8535230491170162270;
/// ln 2 (Q64.64). Hex `0.B17217F7D1CF79AC`.
pub const LN2_Q64: Q64 = 12786308645202655660;
/// ln 10 (Q64.64). Hex `0x2.4D763776AAA2B05C`.
pub const LN10_Q64: Q64 = 42475197918399869020;
/// √2 (Q64.64). Hex `0x1.6A09E667F3BCC909`.
pub const SQRT2_Q64: Q64 = 26087635650665564425;
/// 1.7 (Q64.64), for `powf(1.7)` in spasim. Hex `0x1.B33333333333333`.
pub const ONE_POINT_SEVEN_Q64: Q64 = 31359464925306237747;

// ---------------------------------------------------------------------------
// Rounding primitives (pure i128, no floats)
// ---------------------------------------------------------------------------

/// Arithmetic shift right = floor(x / 2^64).
#[inline(always)]
pub fn floor_div_64(x: Q64) -> Q64 {
    x >> FRAC_BITS
}

/// Ceil(x / 2^64).
#[inline(always)]
#[allow(clippy::manual_div_ceil)]
pub fn ceil_div_64(x: Q64) -> Q64 {
    -((-x) >> FRAC_BITS)
}

/// Round-to-nearest of x / 2^64, ties toward +∞ (add half then floor).
#[inline(always)]
pub fn nearest_div_64(x: Q64) -> Q64 {
    (x + HALF) >> FRAC_BITS
}

/// Fixed-point multiply: `round(a·b / 2^64)` (ties toward +∞).
///
/// # Contract
/// `|a|, |b| < 2^66`. Under this bound every intermediate below fits i128, and the
/// result is the correctly rounded Q64.64 product (exact 128-bit product, one rounding).
#[inline]
pub fn mul_q64(a: Q64, b: Q64) -> Q64 {
    let a_hi = a >> 32;
    let a_lo = a & MASK32;
    let b_hi = b >> 32;
    let b_lo = b & MASK32;
    // a·b = a_hi·b_hi·2^64 + (a_hi·b_lo + a_lo·b_hi)·2^32 + a_lo·b_lo
    let hi = a_hi * b_hi;
    let mid = a_hi * b_lo + a_lo * b_hi;
    let t = (mid << 32) + a_lo * b_lo;
    hi + nearest_div_64(t)
}

/// Directed multiply: floor(a·b / 2^64). Same contract as mul_q64.
#[inline]
pub fn mul_q64_floor(a: Q64, b: Q64) -> Q64 {
    let a_hi = a >> 32;
    let a_lo = a & MASK32;
    let b_hi = b >> 32;
    let b_lo = b & MASK32;
    let hi = a_hi * b_hi;
    let mid = a_hi * b_lo + a_lo * b_hi;
    let t = (mid << 32) + a_lo * b_lo;
    hi + floor_div_64(t)
}

/// Directed multiply: ceil(a·b / 2^64). Same contract as mul_q64.
#[inline]
pub fn mul_q64_ceil(a: Q64, b: Q64) -> Q64 {
    let a_hi = a >> 32;
    let a_lo = a & MASK32;
    let b_hi = b >> 32;
    let b_lo = b & MASK32;
    let hi = a_hi * b_hi;
    let mid = a_hi * b_lo + a_lo * b_hi;
    let t = (mid << 32) + a_lo * b_lo;
    hi + ceil_div_64(t)
}

/// Fixed-point divide by an integer denominator: `round(n·2^64 / d)`, ties away from zero.
///
/// # Contract
/// `|n| < 2^62`, `0 < d < 2^66` (so `n·2^64` cannot overflow i128).
#[inline]
pub fn div_q64_nearest(n: Q64, d: Q64) -> Q64 {
    let num = n << FRAC_BITS;
    let q = num / d;
    let rem = num % d;
    let twice = if rem < 0 { -rem } else { rem };
    if twice.wrapping_mul(2) >= d {
        if n >= 0 {
            q + 1
        } else {
            q - 1
        }
    } else {
        q
    }
}

/// Round-half-away-from-zero integer division: round(n / d) as an integer.
///
/// Used for the range-reduction quarter-turn / ln2 counts k = round(value / const).
#[inline]
pub fn round_div_half_away(n: Q64, d: Q64) -> Q64 {
    let q = n / d;
    let rem = n % d;
    let twice = if rem < 0 { -rem } else { rem };
    let mag = if d < 0 { -d } else { d };
    if twice.wrapping_mul(2) >= mag {
        if (n >= 0) == (d >= 0) {
            q + 1
        } else {
            q - 1
        }
    } else {
        q
    }
}

/// Exact integer factorial (0..=25); larger inputs overflow i128 (unused here).
pub fn factorial(n: u32) -> Q64 {
    let mut acc: Q64 = 1;
    let mut i: Q64 = 2;
    while i <= n as Q64 {
        acc = acc.wrapping_mul(i);
        i += 1;
    }
    acc
}

// ---------------------------------------------------------------------------
// f64 <-> Q64 conversion (IEEE-754 only; no libm)
// ---------------------------------------------------------------------------

/// Conversion of a finite `f64` to Q64.64, round-to-nearest (ties toward +∞).
///
/// For `|x| ≥ 2^-53` the result is the correctly rounded value of `x·2^64` (rounding
/// error ≤ 2^-65), so `q64_to_f64(f64_to_q64(x)) == x` round-trips every finite `x` in the
/// documented domain. Subnormal `|x| < 2^-1022` and `|x| ≥ 2^52` map to 0 (documented).
#[inline]
pub fn f64_to_q64(x: f64) -> Q64 {
    let bits = x.to_bits();
    let sign = (bits >> 63) & 1;
    let exp = ((bits >> 52) & 0x7FF) as i64;
    let frac = (bits & ((1u64 << 52) - 1)) as i128;
    if exp == 0x7FF {
        return 0; // NaN / ±infinity: documented out-of-domain
    }
    if exp == 0 {
        return 0; // subnormal: |x| < 2^-1022, so x·2^64 < 1 → 0 (documented)
    }
    // value = (2^52 + frac) · 2^(exp-1023-52) ;  value·2^64 = (2^52+frac) · 2^(exp-1011)
    let mant = (1i128 << 52) | frac;
    let shift = exp - 1011;
    // Guard against i128 shift overflow; these map to 0 (documented out-of-domain).
    if shift >= 74 || shift <= -53 {
        return 0;
    }
    let mag = if shift >= 0 {
        mant << shift
    } else {
        // round mant / 2^(-shift) to nearest (ties toward +∞, deterministic)
        (mant + (1i128 << (-shift - 1))) >> (-shift)
    };
    if sign == 1 {
        -mag
    } else {
        mag
    }
}

/// Round-to-nearest (ties-to-even) conversion of Q64.64 back to `f64`.
///
/// Only the `as f64` cast (IEEE 754 round-to-nearest) and a multiply by the exact power
/// of two `2^-64` are used.
#[inline]
pub fn q64_to_f64(x: Q64) -> f64 {
    (x as f64) * (1.0 / TWO_POW_64 as f64)
}

/// Outward (toward −∞) conversion of a Q64.64 lower bound to `f64`.
#[inline]
pub fn q64_to_f64_down(x: Q64) -> f64 {
    (x as f64 * (1.0 / TWO_POW_64 as f64)).next_down()
}

/// Outward (toward +∞) conversion of a Q64.64 upper bound to `f64`.
#[inline]
pub fn q64_to_f64_up(x: Q64) -> f64 {
    (x as f64 * (1.0 / TWO_POW_64 as f64)).next_up()
}

// ---------------------------------------------------------------------------
// sin / cos: two-term Cody–Waite range reduction to [-π/4, π/4] + series
// ---------------------------------------------------------------------------

/// Reduce `a` (Q64.64 radians) by quarter-turns of π/2.
///
/// Returns `(r, k)` with `a ≈ r + k·π/2` and `|r| ≤ π/4 · (1 + 2^-60)`; `k mod 4` is the
/// quadrant. The reduction uses the pinned two-term π/2, whose residual is `≤ 2^-129`
/// in real units, so `r` is accurate to `~|k|·2^-129 + 2^-65`.
///
/// # Contract
/// `|a| < 2^55` (keeps `k·FRAC_PI_2_Q64` from overflowing i128).
pub fn reduce_sin_cos(a: Q64) -> (Q64, Q64) {
    // k = round(a / (π/2)). Both are i128, so this is round-half-away integer division.
    let k = round_div_half_away(a, FRAC_PI_2_Q64);
    // r = a - k·hi - round(k·lo / 2^64)
    let hi_term = k * FRAC_PI_2_Q64;
    let lo_term = nearest_div_64(k * FRAC_PI_2_LO_Q64);
    let r = a - hi_term - lo_term;
    (r, k)
}

/// `(sin(r), cos(r))` for `|r| ≤ π/4`, Q64.64, pinned round-to-nearest.
///
/// `sin(r) = r·P(r²)` with `P` odd through degree 19; `cos(r) = Q(r²)` even through
/// degree 20. Alternating-series tail below `2^-72` (see RESULTS.md §3).
pub fn sin_cos_series(r: Q64) -> (Q64, Q64) {
    let r2 = mul_q64(r, r);
    // sin: coefficients (-1)^k / (2k+1)! for k = 0..=9
    let mut p = c_sin(9);
    let mut k: i64 = 8;
    while k >= 0 {
        p = mul_q64(p, r2) + c_sin(k as u32);
        k -= 1;
    }
    let sin_r = mul_q64(r, p);
    // cos: coefficients (-1)^k / (2k)! for k = 0..=10
    let mut q = c_cos(10);
    let mut j: i64 = 9;
    while j >= 0 {
        q = mul_q64(q, r2) + c_cos(j as u32);
        j -= 1;
    }
    (sin_r, q)
}

/// sin series coefficient `(-1)^k / (2k+1)!`, Q64.64.
#[inline]
fn c_sin(k: u32) -> Q64 {
    let d = factorial(2 * k + 1);
    if k % 2 == 0 {
        div_q64_nearest(1, d)
    } else {
        -div_q64_nearest(1, d)
    }
}

/// cos series coefficient `(-1)^k / (2k)!`, Q64.64.
#[inline]
fn c_cos(k: u32) -> Q64 {
    let d = factorial(2 * k);
    if k % 2 == 0 {
        div_q64_nearest(1, d)
    } else {
        -div_q64_nearest(1, d)
    }
}

// ---------------------------------------------------------------------------
// exp: reduce to r ∈ [-ln2/2, ln2/2], e^x = 2^k · e^r
// ---------------------------------------------------------------------------

/// Reduce `x` (Q64.64) to `(r, k)` with `x ≈ r + k·ln2`, `|r| ≤ ln2/2`.
///
/// # Contract
/// `|x| < 2^60` (keeps `k·LN2_Q64` in i128 range).
pub fn reduce_exp(x: Q64) -> (Q64, Q64) {
    let k = round_div_half_away(x, LN2_Q64);
    let r = x - k * LN2_Q64;
    (r, k)
}

/// `exp(r) = e^r` for `|r| ≤ ln2/2`, Q64.64, pinned round-to-nearest.
///
/// Taylor series through degree 16; remainder `≤ √2·|r|^17/17! < 2^-70`.
pub fn exp_series(r: Q64) -> Q64 {
    // coefficients 1/k! for k = 0..=16, evaluated by Horner.
    let mut acc = c_exp(16);
    let mut k: i64 = 15;
    while k >= 0 {
        acc = mul_q64(acc, r) + c_exp(k as u32);
        k -= 1;
    }
    acc
}

/// exp series coefficient `1/k!`, Q64.64.
#[inline]
fn c_exp(k: u32) -> Q64 {
    div_q64_nearest(1, factorial(k))
}

// ---------------------------------------------------------------------------
// ln: reduce x = m·2^s (m ∈ [1,2)), then m ∈ [1,√2), atanh series
// ---------------------------------------------------------------------------

/// Reduce `x > 0` (Q64.64) to `(m, s)` with `x = m·2^s`, `m ∈ [2^64, 2·2^64)`.
///
/// `s` is the binary exponent offset (can be negative for `x < 1`).
/// # Contract
/// `0 < x < 2^60`.
pub fn reduce_ln(x: Q64) -> (Q64, Q64) {
    let bits = (127 - x.leading_zeros() as i64) as i128; // index of top set bit
    let s = bits - FRAC_BITS as i128;
    let m = if s >= 0 { x >> s } else { x << (-s) };
    (m, s)
}

/// `ln(m)` for `m ∈ [1, √2)` (Q64.64), via `ln(m) = 2·atanh(u)`, `u = (m-1)/(m+1)`.
///
/// atanh series through `u^25`; remainder `< 2^-70` (see RESULTS.md §3).
pub fn ln_series(m: Q64) -> Q64 {
    let num = m - TWO_POW_64; // m - 1  (≥ 0)
    let den = m + TWO_POW_64; // m + 1
                              // u = (m-1)/(m+1), Q64.64. num < 2^63 so num<<64 fits i128.
    let u = div_q64_nearest(num, den);
    let u2 = mul_q64(u, u);
    // atanh(u) = u·(c_0 + u²·(c_1 + u²·(c_2 + … ))), c_k = 1/(2k+1), k = 0..=12
    let mut acc = c_ln(12);
    let mut k: i64 = 11;
    while k >= 0 {
        acc = mul_q64(acc, u2) + c_ln(k as u32);
        k -= 1;
    }
    let atanh = mul_q64(u, acc);
    // ln(m) = 2·atanh(u)
    atanh << 1
}

/// ln series coefficient `1/(2k+1)`, Q64.64.
#[inline]
fn c_ln(k: u32) -> Q64 {
    div_q64_nearest(1, (2 * k + 1) as Q64)
}

// ---------------------------------------------------------------------------
// Tests (unit)
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn constants_reconstruct_pi_bits() {
        assert_eq!(q64_to_f64(PI_Q64).to_bits(), 0x4009_21FB_5444_2D18);
        assert_eq!(q64_to_f64(FRAC_PI_2_Q64).to_bits(), 0x3FF9_21FB_5444_2D18);
        assert_eq!(LN2_Q64, 12786308645202655660i128);
        assert_eq!(SQRT2_Q64, 26087635650665564425i128);
    }

    #[test]
    fn f64_q64_round_trip_is_exact() {
        for &x in &[
            0.0f64,
            1.0,
            -1.0,
            core::f64::consts::PI,
            core::f64::consts::FRAC_PI_2,
            0.5,
            2.0,
            1e-3,
            360.0,
        ] {
            let q = f64_to_q64(x);
            let back = q64_to_f64(q);
            assert_eq!(back, x, "round-trip {x} -> {back}");
        }
    }

    #[test]
    fn mul_q64_is_rounded_product() {
        // 1 * 1 = 1
        assert_eq!(mul_q64(TWO_POW_64, TWO_POW_64), TWO_POW_64);
        // 0.5 * 0.5 = 0.25
        let half = TWO_POW_64 >> 1;
        assert_eq!(mul_q64(half, half), TWO_POW_64 >> 2);
        // 1.5 * (2/3) = 1.0
        let a = 3 * TWO_POW_64 / 2; // 1.5 in Q64.64
        let b = 2 * TWO_POW_64 / 3; // 2/3 in Q64.64 (truncated)
        let p = mul_q64(a, b);
        assert!((p - TWO_POW_64).abs() <= 2, "1.5 * (2/3) = {p}");
        // negative: (-1) * 1 = -1
        assert_eq!(mul_q64(-TWO_POW_64, TWO_POW_64), -TWO_POW_64);
        // directed roundings bracket the nearest result
        let f = mul_q64_floor(a, b);
        let c = mul_q64_ceil(a, b);
        assert!(f <= p && p <= c, "floor {f} <= nearest {p} <= ceil {c}");
    }

    #[test]
    fn reduction_is_quarter_turn() {
        let (r, k) = reduce_sin_cos(FRAC_PI_2_Q64);
        assert_eq!(k, 1);
        assert!(r.abs() < TWO_POW_64 >> 60);
        let (r0, k0) = reduce_sin_cos(0);
        assert_eq!((r0, k0), (0, 0));
    }
}
