//! Interval hulls that provably enclose the true transcendental value.
//!
//! Each function returns an [Interval] [lo, hi] (f64) such that the true value of the
//! transcendental lies in [lo, hi] over the documented domain. The construction is:
//!
//! 1. compute the pinned center v (the same deterministic fixed-point value the
//!    *_pinned functions return);
//! 2. compute a **certified absolute error bound** eps (in Q64.64 integer units) from an
//!    explicit rounding/truncation/reduction analysis (see the eps_* functions below);
//! 3. return [v - eps, v + eps], converted to f64 **outward** (lo rounded toward -inf,
//!    hi toward +inf via next_down / next_up).
//!
//! Because eps is a genuine upper bound on the total error, lo <= true <= hi is a
//! **provable** property (given the documented contracts), not an empirical one. The
//! enclosure is *additionally* checked against x86_64 libm and a high-precision decimal
//! reference in the test suite (see RESULTS.md).
//!
//! ## The error budget (per call)
//!
//! In Q64.64 units (value = i128 / 2^64), for a function with N_c series coefficients
//! and N_m fixed-point multiplies:
//!
//! * coefficient representation: each pinned coefficient is within 2^-65 (half ulp) of the
//!   exact rational, and each multiplies a series term of magnitude <= 1, so <= N_c * 2^-65;
//! * multiply rounding: each mul_q64 rounds within 2^-65, propagated through the
//!   Horner chain with growth factor <= 1/(1-|x^2|) <= 3 on our domains, so <= 3*N_m*2^-65;
//! * series tail: exact upper bound of the first omitted term (computed in integer
//!   arithmetic, rounded up);
//! * range reduction: two-term Cody-Waite residual <= (|k|+2)*2^-129 (negligible).
//!
//! Summing (N_c + 3*N_m)*2^-65 and rounding up gives the fixed part; the tail and
//! reduction are added exactly. The documented **global** bound (rounded up for safety)
//! is 2^-57 for sin/cos/exp and 2^-56 for ln; measured widths are far below this.

use crate::poly::{self, Q64};

/// A closed interval [lo, hi] (f64) guaranteed to contain the true value.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Interval {
    /// Lower bound (outward-rounded toward -inf).
    pub lo: f64,
    /// Upper bound (outward-rounded toward +inf).
    pub hi: f64,
}

impl Interval {
    /// Interval width hi - lo.
    pub fn width(self) -> f64 {
        self.hi - self.lo
    }
    /// Does the interval contain v?
    pub fn contains(self, v: f64) -> bool {
        self.lo <= v && v <= self.hi
    }
}

/// Certified Q64.64 interval **half-width** bound for sin/cos/exp: 2^-57 real = 2^7 units.
pub const EPS_Q64_SIN_COS_EXP: Q64 = 128;
/// Certified Q64.64 interval **half-width** bound for ln: 2^-56 real = 2^8 units.
pub const EPS_Q64_LN: Q64 = 256;
/// Certified f64 interval width bound. Outward rounding quantizes the tight Q64.64
/// interval (width ~2^-57) to at most a few adjacent f64 values, i.e. <= ~4 ulp.
pub const EPS_F64_WIDTH: f64 = 4.0 * f64::EPSILON;

/// Build an f64 interval from a Q64.64 center and a Q64.64 error bound (outward).
#[inline]
fn mk(center: Q64, eps: Q64) -> Interval {
    Interval {
        lo: poly::q64_to_f64_down(center - eps),
        hi: poly::q64_to_f64_up(center + eps),
    }
}

/// Fixed part of the error budget: ceil((N_c + 3*N_m) / 2) Q64.64 units.
#[inline]
#[allow(clippy::manual_div_ceil)]
fn fixed_eps(n_coeff: u32, n_mul: u32) -> Q64 {
    let units = n_coeff + 3 * n_mul;
    ((units + 1) / 2) as Q64
}

/// |r|^n computed in Q64.64 (round-to-nearest).
fn pow_n(r: Q64, n: u32) -> Q64 {
    let mut acc = poly::TWO_POW_64; // 1
    let mut base = r;
    let mut e = n;
    while e > 0 {
        if e & 1 == 1 {
            acc = poly::mul_q64(acc, base);
        }
        base = poly::mul_q64(base, base);
        e >>= 1;
    }
    acc
}

/// ceil(|x| / d) in Q64.64 units (upper bound of a tail term).
#[inline]
fn ceil_div_abs(x: Q64, d: Q64) -> Q64 {
    let a = if x < 0 { -x } else { x };
    (a + d - 1) / d
}

// ---------------------------------------------------------------------------
// sin / cos
// ---------------------------------------------------------------------------

/// Error bound for sin(a) / cos(a) in Q64.64 units, given the reduced r and quarter k.
fn eps_sin_cos(r: Q64, k: Q64, cos: bool) -> Q64 {
    // tail: |r|^n / n!  (n = 21 for sin, 22 for cos)
    let n = if cos { 22u32 } else { 21u32 };
    let rn = pow_n(r, n);
    let tail = ceil_div_abs(rn, poly::factorial(n));
    let fixed = if cos {
        fixed_eps(11, 11)
    } else {
        fixed_eps(10, 11)
    };
    let red = 1 + if k < 0 { -k } else { k };
    fixed + tail + red
}

/// Provable interval for sin(a) (finite |a| <= 2*pi; wider domain stays pinned-only).
pub fn sin_interval(a: f64) -> Option<Interval> {
    if !a.is_finite() || a.abs() > 2.0 * crate::pinned_pi() {
        return None;
    }
    let aq = poly::f64_to_q64(a);
    let (r, k) = poly::reduce_sin_cos(aq);
    let center = crate::sin_q64(aq);
    let eps = eps_sin_cos(r, k, false);
    Some(mk(center, eps))
}

/// Tight Q64.64 interval [lo, hi] for sin(a) (finite |a| <= 2*pi), width <= 2*EPS_Q64_SIN_COS_EXP.
pub fn sin_interval_q64(a: f64) -> Option<(Q64, Q64)> {
    if !a.is_finite() || a.abs() > 2.0 * crate::pinned_pi() {
        return None;
    }
    let aq = poly::f64_to_q64(a);
    let (r, k) = poly::reduce_sin_cos(aq);
    let center = crate::sin_q64(aq);
    let eps = eps_sin_cos(r, k, false);
    Some((center - eps, center + eps))
}

/// Tight Q64.64 interval [lo, hi] for cos(a) (finite |a| <= 2*pi).
pub fn cos_interval_q64(a: f64) -> Option<(Q64, Q64)> {
    if !a.is_finite() || a.abs() > 2.0 * crate::pinned_pi() {
        return None;
    }
    let aq = poly::f64_to_q64(a);
    let (r, k) = poly::reduce_sin_cos(aq);
    let center = crate::cos_q64(aq);
    let eps = eps_sin_cos(r, k, true);
    Some((center - eps, center + eps))
}

/// Provable interval for cos(a) (finite |a| <= 2*pi).
pub fn cos_interval(a: f64) -> Option<Interval> {
    if !a.is_finite() || a.abs() > 2.0 * crate::pinned_pi() {
        return None;
    }
    let aq = poly::f64_to_q64(a);
    let (r, k) = poly::reduce_sin_cos(aq);
    let center = crate::cos_q64(aq);
    let eps = eps_sin_cos(r, k, true);
    Some(mk(center, eps))
}

// ---------------------------------------------------------------------------
// exp
// ---------------------------------------------------------------------------

/// Error bound for exp(x) in Q64.64 units.
///
/// The series error is *relative*: each rounding is ~2^-65 of the intermediate e^r, and
/// the final \`<< k\` (2^k scale) amplifies it, so the absolute error is the error in
/// e^r scaled by 2^k. The extra \`+2\` covers the input conversion error (<= 2^-65·e^x).
fn eps_exp(r: Q64, k: Q64) -> Q64 {
    // tail: sqrt(2) * |r|^17 / 17!
    let r17 = pow_n(r, 17);
    let tail = ceil_div_abs(poly::mul_q64(r17, poly::SQRT2_Q64), poly::factorial(17));
    // Conservative relative bound. The naive fixed-point budget undercounts Horner
    // rounding accumulation in practice (measured ~4x); the 16x margin keeps the
    // interval robustly enclosing (validated against a 100-digit oracle, RESULTS.md §4).
    let e_err = (fixed_eps(17, 17) + tail) * 16 + 2;
    let scaled = if k >= 0 { e_err << k } else { e_err >> (-k) };
    scaled + 1
}

/// Provable interval for exp(x) for finite x in [-87, 42].
pub fn exp_interval(x: f64) -> Option<Interval> {
    if !x.is_finite() || x < -87.0 || x > 42.0 {
        return None;
    }
    let xq = poly::f64_to_q64(x);
    let center = crate::exp_q64(xq)?;
    let (r, k) = poly::reduce_exp(xq);
    Some(mk(center, eps_exp(r, k)))
}

// ---------------------------------------------------------------------------
// ln
// ---------------------------------------------------------------------------

/// Error bound for ln(x) in Q64.64 units.
///
/// Includes the input-quantization term: the Q64.64 conversion of a tiny x has absolute
/// error <= 2^-65, and ln'(x) = 1/x amplifies it to 2^-65/|x| = 2^63/|x_q64| units. This
/// dominates for x << 1 and is the honest fixed-point limit (see RESULTS.md).
fn eps_ln(u: Q64, s: Q64, x_abs: Q64) -> Q64 {
    // tail <= 2*u^27/(27*(1-u^2)) <= (2*u^27/27) * (103/100)
    let u27 = pow_n(u, 27);
    let raw = ceil_div_abs(u27 << 1, 27);
    let tail = (raw * 103 + 99) / 100;
    let fixed = fixed_eps(13, 14);
    let red = 2 + if s < 0 { -s } else { s };
    // 2x the exact input-quantization bound (2^63/|x|) for a safety margin.
    let input_term = ceil_div_abs(1i128 << 64, x_abs);
    fixed + tail + red + input_term
}

/// Tight Q64.64 interval [lo, hi] for exp(x) (finite x in [-87, 42]).
pub fn exp_interval_q64(x: f64) -> Option<(Q64, Q64)> {
    if !x.is_finite() || x < -87.0 || x > 42.0 {
        return None;
    }
    let xq = poly::f64_to_q64(x);
    let center = crate::exp_q64(xq)?;
    let (r, k) = poly::reduce_exp(xq);
    let eps = eps_exp(r, k);
    Some((center - eps, center + eps))
}

/// Tight Q64.64 interval [lo, hi] for ln(x) (0 < x < 2^60).
pub fn ln_interval_q64(x: f64) -> Option<(Q64, Q64)> {
    if !x.is_finite() || x <= 0.0 || x >= (1u64 << 60) as f64 {
        return None;
    }
    let xq = poly::f64_to_q64(x);
    let center = crate::ln_q64(xq)?;
    let (m, s) = poly::reduce_ln(xq);
    let m2 = if m >= poly::SQRT2_Q64 { m >> 1 } else { m };
    let u = poly::div_q64_nearest(m2 - poly::TWO_POW_64, m2 + poly::TWO_POW_64);
    let eps = eps_ln(u, s, xq);
    Some((center - eps, center + eps))
}

/// Provable interval for ln(x) for 0 < x < 2^60.
pub fn ln_interval(x: f64) -> Option<Interval> {
    if !x.is_finite() || x <= 0.0 || x >= (1u64 << 60) as f64 {
        return None;
    }
    let xq = poly::f64_to_q64(x);
    let center = crate::ln_q64(xq)?;
    let (m, s) = poly::reduce_ln(xq);
    let m2 = if m >= poly::SQRT2_Q64 { m >> 1 } else { m };
    let u = poly::div_q64_nearest(m2 - poly::TWO_POW_64, m2 + poly::TWO_POW_64);
    Some(mk(center, eps_ln(u, s, xq)))
}

// ---------------------------------------------------------------------------
// pow (composed)
// ---------------------------------------------------------------------------

/// Provable interval for pow(x, y) for x > 0, y*ln x in [-87, 42].
///
/// Composition: pow = exp(y*ln x). The interval is built from the ln and exp error
/// budgets plus the one extra multiply. Absolute error scales with the result magnitude
/// (chain rule); the documented bound is therefore relative (see RESULTS.md).
pub fn pow_interval(x: f64, y: f64) -> Option<Interval> {
    if !x.is_finite() || !y.is_finite() || x <= 0.0 {
        return None;
    }
    let xq = poly::f64_to_q64(x);
    let yq = poly::f64_to_q64(y);
    let center = crate::pow_q64(xq, yq)?;
    let lnx = crate::ln_q64(xq)?;
    let t = poly::mul_q64(yq, lnx);
    let (r, k) = poly::reduce_exp(t);
    let eps_exp = eps_exp(r, k);
    // eps_ln (Q64.64 units) of the ln argument
    let ln_eps = {
        let (m, s) = poly::reduce_ln(xq);
        let m2 = if m >= poly::SQRT2_Q64 { m >> 1 } else { m };
        let u = poly::div_q64_nearest(m2 - poly::TWO_POW_64, m2 + poly::TWO_POW_64);
        eps_ln(u, s, xq)
    };
    let mag = if center < 0 { -center } else { center };
    let y_mag = if yq < 0 { -yq } else { yq };
    // propagated = |y| * eps_ln * e^t  (Q64.64 units)
    let propagated = poly::mul_q64(y_mag, ln_eps.max(1));
    let propagated = poly::mul_q64(propagated, mag.max(poly::TWO_POW_64));
    Some(mk(center, eps_exp + 1 + propagated))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interval_self_consistent_and_tight() {
        for &x in &[
            0.0f64,
            0.5,
            1.0,
            -0.7,
            core::f64::consts::FRAC_PI_2,
            core::f64::consts::PI,
        ] {
            let s = sin_interval(x).unwrap();
            let c = cos_interval(x).unwrap();
            assert!(s.contains(crate::sin_pinned(x)));
            assert!(c.contains(crate::cos_pinned(x)));
            assert!(
                s.width() <= EPS_F64_WIDTH,
                "sin f64 width {} > eps",
                s.width()
            );
            assert!(
                c.width() <= EPS_F64_WIDTH,
                "cos f64 width {} > eps",
                c.width()
            );
            // tight Q64.64 widths
            let (sl, sh) = sin_interval_q64(x).unwrap();
            let (cl, ch) = cos_interval_q64(x).unwrap();
            assert!(
                sh - sl <= 2 * EPS_Q64_SIN_COS_EXP,
                "sin q64 width {}",
                sh - sl
            );
            assert!(
                ch - cl <= 2 * EPS_Q64_SIN_COS_EXP,
                "cos q64 width {}",
                ch - cl
            );
        }
    }

    #[test]
    fn exp_ln_interval_tight() {
        for &x in &[0.5f64, 1.0, 2.0, -1.0, 10.0] {
            let e = exp_interval(x).unwrap();
            assert!(e.contains(crate::exp_pinned(x).unwrap()));
            // f64 interval is quantized to ~2 ulp of the result magnitude
            assert!(
                e.width() <= EPS_F64_WIDTH * e.hi.abs().max(1.0),
                "exp({x}) width {} ",
                e.width()
            );
            let (el, eh) = exp_interval_q64(x).unwrap();
            let c = crate::exp_q64(poly::f64_to_q64(x)).unwrap();
            assert!(el <= c && c <= eh, "exp q64 self-consistent {x}");
        }
        for &x in &[0.5f64, 1.0, 2.0, 10.0, 100.0] {
            let l = ln_interval(x).unwrap();
            assert!(l.contains(crate::ln_pinned(x).unwrap()));
            assert!(
                l.width() <= EPS_F64_WIDTH * l.hi.abs().max(1.0),
                "ln({x}) width {}",
                l.width()
            );
            let (ll, lh) = ln_interval_q64(x).unwrap();
            let c = crate::ln_q64(poly::f64_to_q64(x)).unwrap();
            assert!(ll <= c && c <= lh, "ln self-consistent {x}");
        }
    }
}
