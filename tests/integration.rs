//! Integration tests: known values, interval enclosure vs libm, edge cases, no-panic
//! domain handling, the fixed-input lattice bit-identity digests, and rotation exactness.
//!
//! The lattice digests below are computed **once** on x86_64 and pinned as golden
//! constants. Because the deterministic path is pure i128 integer arithmetic (no float
//! transcendental, no FMA), the Q64 digests are architecture-independent by construction;
//! the f64 digests additionally depend only on IEEE-754 round-to-nearest conversions.
//! Running these same tests on aarch64 must reproduce the identical digests.

use deterministic_transcendental::interval::*;
use deterministic_transcendental::poly::f64_to_q64;
use deterministic_transcendental::rotate::*;
use deterministic_transcendental::*;

const PI: f64 = std::f64::consts::PI;

/// FNV-1a 64 over a byte slice (deterministic, no deps).
fn fnv1a64(bytes: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &b in bytes {
        h ^= b as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01B3);
    }
    h
}

/// Uniform sweep over [-2pi, 2pi].
fn sweep_lattice(n: usize) -> Vec<f64> {
    let lo = -2.0 * PI;
    let hi = 2.0 * PI;
    (0..n)
        .map(|i| lo + (hi - lo) * (i as f64) / ((n - 1) as f64))
        .collect()
}

/// Deterministic 64-bit LCG lattice over [-2pi, 2pi].
fn lcg_lattice(n: usize) -> Vec<f64> {
    let mut s: u64 = 0x9E37_79B9_7F4A_7C15;
    let lo = -2.0 * PI;
    let hi = 2.0 * PI;
    (0..n)
        .map(|_| {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let u = (s >> 11) as f64 / (1u64 << 53) as f64;
            lo + (hi - lo) * u
        })
        .collect()
}

fn full_lattice() -> Vec<f64> {
    let mut v = sweep_lattice(32768);
    v.extend(lcg_lattice(32768));
    v
}

// ---------------------------------------------------------------------------
// Known values (accuracy vs libm; the pinned path is deterministic, not "more accurate")
// ---------------------------------------------------------------------------

#[test]
fn known_trig_values_match_libm_to_1ulp() {
    let cases = [
        (0.0, 0.0, 1.0),
        (PI / 2.0, 1.0, 0.0),
        (PI, 0.0, -1.0),
        (3.0 * PI / 2.0, -1.0, 0.0),
        (PI / 6.0, 0.5, 0.8660254037844386),
        (PI / 4.0, 0.7071067811865475, 0.7071067811865475),
        (-PI / 2.0, -1.0, 0.0),
    ];
    for (a, s, c) in cases {
        let sp = sin_pinned(a);
        let cp = cos_pinned(a);
        let ulp = 2.0 * f64::EPSILON; // 1 ulp at magnitude 1
        assert!((sp - s).abs() <= ulp, "sin({a}) = {sp} vs {s}");
        assert!((cp - c).abs() <= ulp, "cos({a}) = {cp} vs {c}");
        // also within 1 ulp of libm itself
        assert!((sp - a.sin()).abs() <= ulp, "sin({a}) vs libm");
        assert!((cp - a.cos()).abs() <= ulp, "cos({a}) vs libm");
    }
}

#[test]
fn pinned_pi_matches_ieee_and_std() {
    assert_eq!(pinned_pi().to_bits(), 0x4009_21FB_5444_2D18);
    assert_eq!(pinned_frac_pi_2().to_bits(), 0x3FF9_21FB_5444_2D18);
    assert_eq!(PINNED_PI_BITS, 0x4009_21FB_5444_2D18);
    assert_eq!(PINNED_FRAC_PI_2_BITS, 0x3FF9_21FB_5444_2D18);
    // must equal the correctly-rounded std constants (same pattern)
    assert_eq!(pinned_pi().to_bits(), std::f64::consts::PI.to_bits());
    assert_eq!(
        pinned_frac_pi_2().to_bits(),
        std::f64::consts::FRAC_PI_2.to_bits()
    );
}

#[test]
fn wr_pinned_matches_spasim_formula() {
    // wr = (pi/2)/(r+1); at r = 1 -> pi/4.
    assert_eq!(wr_pinned(1.0), pinned_frac_pi_2() / 2.0);
    assert_eq!(
        wr_pinned(1.0).to_bits(),
        (std::f64::consts::FRAC_PI_2 / 2.0).to_bits()
    );
}

#[test]
fn exp_ln_pow_known_values() {
    let e = exp_pinned(1.0).unwrap();
    assert!((e - 1.0f64.exp()).abs() <= 2.0 * f64::EPSILON);
    assert!((exp_pinned(0.0).unwrap() - 1.0).abs() <= f64::EPSILON);
    assert!((exp_pinned(-1.0).unwrap() - (-1.0f64).exp()).abs() <= 2.0 * f64::EPSILON);
    assert!((ln_pinned(1.0).unwrap()).abs() <= f64::EPSILON);
    assert!((ln_pinned(e).unwrap() - 1.0).abs() <= 2.0 * f64::EPSILON);
    assert!((pow_pinned(2.0, 3.0).unwrap() - 8.0).abs() <= 4.0 * f64::EPSILON);
    assert!((pow10_pinned(3.0).unwrap() - 1000.0).abs() <= 1e-12);
    assert!((pow_1p7_pinned(1.0).unwrap() - 1.0).abs() <= f64::EPSILON);
    assert!((pow_1p7_pinned(2.0).unwrap() - 2.0f64.powf(1.7)).abs() <= 1e-12);
}

// ---------------------------------------------------------------------------
// Edge cases and no-panic domain handling
// ---------------------------------------------------------------------------

#[test]
fn no_panics_and_domain_errors() {
    assert!(sin_pinned(f64::NAN).is_nan());
    assert!(cos_pinned(f64::INFINITY).is_nan());
    assert!(cos_pinned(f64::NEG_INFINITY).is_nan());
    // out-of-domain -> None
    assert!(exp_pinned(999.0).is_none());
    assert!(exp_pinned(-999.0).is_none());
    assert!(ln_pinned(0.0).is_none());
    assert!(ln_pinned(-1.0).is_none());
    assert!(pow_pinned(0.0, 2.0).is_none());
    assert!(pow_pinned(-2.0, 2.0).is_none());
    assert!(pow10_pinned(100.0).is_none());
    // subnormal input: no panic, exact conversion to Q64 yields 0 -> sin(0)=0
    assert_eq!(sin_pinned(f64::MIN_POSITIVE), 0.0);
    assert_eq!(sin_pinned(f64::MIN_POSITIVE * 2.0), 0.0);
    // tiny-but-normal inputs still work and are tiny
    assert!(sin_pinned(1e-300).abs() < 1e-300);
}

#[test]
fn exact_axis_and_boundary_points() {
    // near poles
    let hp = std::f64::consts::FRAC_PI_2;
    assert!(sin_pinned(hp) > 0.999999999999999);
    assert!(cos_pinned(hp).abs() < 1e-15);
    assert!(
        (cos_pinned(std::f64::consts::PI) + 1.0).abs() < 1e-15,
        "cos(pi) ~ -1"
    );
    assert!((sin_pinned(std::f64::consts::PI)).abs() < 1e-15);
    // two full turns reduce correctly (compare against libm of the *same* input)
    let a = 4.0 * PI + 0.123;
    assert!(
        (sin_pinned(a) - a.sin()).abs() <= 2.0 * f64::EPSILON,
        "reduce {a}"
    );
    // large-but-in-domain argument
    let b = 1e6_f64;
    assert!(sin_pinned(b).is_finite());
    assert!(
        (sin_pinned(b) - b.sin()).abs() <= 2.0 * f64::EPSILON,
        "large arg"
    );
}

// ---------------------------------------------------------------------------
// Interval enclosure vs libm oracle
// ---------------------------------------------------------------------------

#[test]
fn interval_encloses_libm_oracle() {
    // libm itself is approximate (<= ~0.55 ulp for sin/cos); pad by 4 ulp.
    let pad = 4.0 * f64::EPSILON;
    let mut checked = 0usize;
    let mut worst = 0.0f64;
    for &x in &[
        0.0,
        1e-9,
        0.5,
        1.0,
        1.5,
        PI / 2.0,
        PI,
        3.0 * PI / 2.0,
        -0.25,
        -1.0,
        2.0 * PI,
        -2.0 * PI,
    ] {
        for &y in &[x, x.next_up(), x.next_down()] {
            let (Some(s), Some(c)) = (sin_interval(y), cos_interval(y)) else {
                continue; // outside the documented interval domain (e.g. next_up(2pi))
            };
            assert!(
                s.contains(y.sin())
                    || (y.sin() - s.hi).abs() <= pad
                    || (s.lo - y.sin()).abs() <= pad,
                "sin({y})"
            );
            assert!(
                c.contains(y.cos())
                    || (y.cos() - c.hi).abs() <= pad
                    || (c.lo - y.cos()).abs() <= pad,
                "cos({y})"
            );
            worst = worst.max((y.sin() - sin_pinned(y)).abs());
            checked += 1;
        }
    }
    assert!(checked > 0);
    assert!(worst <= 2.0 * f64::EPSILON, "worst |sin - libm| = {worst}");
}

#[test]
fn interval_encloses_libm_dense_lattice() {
    let pad = 4.0 * f64::EPSILON;
    let lattice = full_lattice();
    let mut max_dist = 0.0f64;
    let mut max_width = 0.0f64;
    for &x in &lattice {
        let s = sin_interval(x).unwrap();
        let c = cos_interval(x).unwrap();
        let libm_s = x.sin();
        let libm_c = x.cos();
        assert!(
            libm_s >= s.lo - pad && libm_s <= s.hi + pad,
            "sin encloses {x}"
        );
        assert!(
            libm_c >= c.lo - pad && libm_c <= c.hi + pad,
            "cos encloses {x}"
        );
        max_dist = max_dist.max((sin_pinned(x) - libm_s).abs());
        max_width = max_width.max(s.width()).max(c.width());
    }
    assert!(
        max_dist <= 2.0 * f64::EPSILON,
        "max |sin_pinned - libm| = {max_dist}"
    );
    assert!(max_width <= EPS_F64_WIDTH, "max f64 width {max_width}");
}

#[test]
fn exp_ln_pow_intervals_enclose_libm() {
    for &x in &[-10.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0, 10.0, 20.0, 40.0] {
        let iv = exp_interval(x).unwrap();
        let libm = x.exp();
        let pad = 8.0 * f64::EPSILON * libm.abs().max(1.0);
        assert!(libm >= iv.lo - pad && libm <= iv.hi + pad, "exp({x})");
    }
    for &x in &[1e-9, 0.1, 0.5, 1.0, 2.0, 10.0, 100.0, 1e6] {
        let iv = ln_interval(x).unwrap();
        let libm = x.ln();
        let pad = 8.0 * f64::EPSILON * libm.abs().max(1.0);
        assert!(libm >= iv.lo - pad && libm <= iv.hi + pad, "ln({x})");
    }
    for &(x, y) in &[
        (2.0, 3.0),
        (10.0, 2.0),
        (2.0, 1.7),
        (0.5, 2.0),
        (100.0, 1.7),
    ] {
        let iv = pow_interval(x, y).unwrap();
        let libm = x.powf(y);
        // pow interval is relative (error scales with result magnitude)
        let pad = 1e-14 * libm.abs().max(1.0);
        assert!(libm >= iv.lo - pad && libm <= iv.hi + pad, "pow({x},{y})");
    }
}

// ---------------------------------------------------------------------------
// Lattice bit-identity digests (golden, x86_64; must reproduce on aarch64)
// ---------------------------------------------------------------------------

// Golden digests are filled in after the first measured run.
const GOLDEN_SIN_Q64: u64 = 0x5f64_602f_d30d_0adf;
const GOLDEN_COS_Q64: u64 = 0x6b89_9b2c_b96e_2572;
const GOLDEN_SIN_F64: u64 = 0xa33c_01c9_4df5_b2af;
const GOLDEN_COS_F64: u64 = 0x42bc_3198_9aa5_497c;
const GOLDEN_EXP_Q64: u64 = 0xcd44_ef74_86e2_c657;
const GOLDEN_LN_Q64: u64 = 0x0341_51c1_e3fe_3b30;

#[test]
fn lattice_bit_identity_digest() {
    let lattice = full_lattice();
    assert_eq!(lattice.len(), 65536);

    let mut sin_q = Vec::with_capacity(lattice.len());
    let mut cos_q = Vec::with_capacity(lattice.len());
    let mut sin_f = Vec::with_capacity(lattice.len());
    let mut cos_f = Vec::with_capacity(lattice.len());
    for &x in &lattice {
        let aq = f64_to_q64(x);
        sin_q.push(sin_q64(aq));
        cos_q.push(cos_q64(aq));
        sin_f.push(sin_pinned(x).to_bits());
        cos_f.push(cos_pinned(x).to_bits());
    }

    let mut sinq_bytes = Vec::new();
    let mut cosq_bytes = Vec::new();
    for i in 0..lattice.len() {
        sinq_bytes.extend_from_slice(&sin_q[i].to_le_bytes());
        cosq_bytes.extend_from_slice(&cos_q[i].to_le_bytes());
    }
    let d_sin_q = fnv1a64(&sinq_bytes);
    let d_cos_q = fnv1a64(&cosq_bytes);
    let d_sin_f = fnv1a64(&le_bytes(&sin_f));
    let d_cos_f = fnv1a64(&le_bytes(&cos_f));

    // exp / ln lattice digests (Q64 core)
    let mut exp_bytes = Vec::new();
    let mut ln_bytes = Vec::new();
    for i in 0..4096 {
        let x = 0.001 + (i as f64) * 40.0 / 4095.0; // (0, 40] for exp; skip for ln
        let xq = f64_to_q64(x);
        if let Some(e) = exp_q64(xq) {
            exp_bytes.extend_from_slice(&e.to_le_bytes());
        }
        if let Some(l) = ln_q64(xq) {
            ln_bytes.extend_from_slice(&l.to_le_bytes());
        }
    }
    let d_exp = fnv1a64(&exp_bytes);
    let d_ln = fnv1a64(&ln_bytes);

    println!("MEASURED sin_q64={d_sin_q:#018x} cos_q64={d_cos_q:#018x}");
    println!("MEASURED sin_f64={d_sin_f:#018x} cos_f64={d_cos_f:#018x}");
    println!("MEASURED exp_q64={d_exp:#018x} ln_q64={d_ln:#018x}");

    // Assertions against the pinned goldens (set after the first measured run).
    assert_eq!(d_sin_q, GOLDEN_SIN_Q64);
    assert_eq!(d_cos_q, GOLDEN_COS_Q64);
    assert_eq!(d_sin_f, GOLDEN_SIN_F64);
    assert_eq!(d_cos_f, GOLDEN_COS_F64);
    assert_eq!(d_exp, GOLDEN_EXP_Q64);
    assert_eq!(d_ln, GOLDEN_LN_Q64);
}

/// Small-x lattice: exercises the round-to-nearest f64→Q64 path (|x| < 2^-12) and
/// subnormal inputs, whose bit pattern is still a pure function of the input bits.
#[test]
fn small_x_bit_identity_digest() {
    let mut pts = Vec::new();
    // log-spaced sweep in [2^-30, 2^-10] and negatives
    for i in 0..2048 {
        let t = i as f64 / 2047.0;
        let mag = 2f64.powf(-30.0 + t * 20.0); // 2^-30 .. 2^-10
        pts.push(mag);
        pts.push(-mag);
    }
    pts.push(f64::MIN_POSITIVE);
    pts.push(f64::MIN_POSITIVE * 2.0);
    pts.push(2f64.powi(-1022)); // smallest normal

    let mut bytes = Vec::new();
    for &x in &pts {
        let q = f64_to_q64(x);
        bytes.extend_from_slice(&sin_q64(q).to_le_bytes());
        bytes.extend_from_slice(&cos_q64(q).to_le_bytes());
        bytes.extend_from_slice(&sin_pinned(x).to_bits().to_le_bytes());
        bytes.extend_from_slice(&cos_pinned(x).to_bits().to_le_bytes());
    }
    let d = fnv1a64(&bytes);
    println!("MEASURED small_x={d:#018x}");
    assert_eq!(d, GOLDEN_SMALL_X);
}

const GOLDEN_SMALL_X: u64 = 0xf7fd_2f8b_57f6_80ca;

fn le_bytes(bits: &[u64]) -> Vec<u8> {
    let mut v = Vec::with_capacity(bits.len() * 8);
    for &b in bits {
        v.extend_from_slice(&b.to_le_bytes());
    }
    v
}

// ---------------------------------------------------------------------------
// Rotation exactness
// ---------------------------------------------------------------------------

#[test]
fn rotation_exact_rational_and_norm_preserved() {
    for t in TRIPLES {
        for &(x, y) in &[
            (1i64, 0i64),
            (0, 1),
            (3, 4),
            (-7, 12),
            (100, 1),
            (2, -3),
            (0, 0),
        ] {
            let out = rotate_i64(x, y, t);
            assert!(norm2_preserved(x, y, out), "{t:?} ({x},{y}) -> {out:?}");
        }
        // half-integer input preserves norm too
        for &(x, y) in &[(1i64, 3i64), (5, 7), (-1, 9)] {
            let out = rotate_half(x, y, t);
            // (x/2)^2 + (y/2)^2 == scaled: check with denominator 4
            let lhs = {
                let a = out.0.num as i128 * out.1.den as i128;
                let b = out.1.num as i128 * out.0.den as i128;
                a * a + b * b
            };
            let rhs = ((x as i128) * (x as i128) + (y as i128) * (y as i128))
                * (out.0.den as i128)
                * (out.0.den as i128)
                * (out.1.den as i128)
                * (out.1.den as i128)
                / 4;
            assert_eq!(lhs, rhs, "half {t:?} ({x},{y})");
        }
    }
}

#[test]
fn rotation_3_4_5_known_rationals() {
    // (1,0) -> (3/5, 4/5); (0,1) -> (-4/5, 3/5).
    let a = rotate_i64(1, 0, T_3_4_5);
    assert_eq!(a.0, Rational::new(3, 5).unwrap());
    assert_eq!(a.1, Rational::new(4, 5).unwrap());
    let b = rotate_i64(0, 1, T_3_4_5);
    assert_eq!(b.0, Rational::new(-4, 5).unwrap());
    assert_eq!(b.1, Rational::new(3, 5).unwrap());
}

#[test]
fn dyadic_quarter_turn_has_no_non_axis() {
    // gridclaw golden: k = 0..12 → 4 axis solutions per k, 0 non-axis [proved + measured].
    for k in 0..=12u32 {
        let (axis, non_axis) = dyadic_solutions(k);
        assert_eq!((axis, non_axis), (4, 0), "k={k}");
    }
}
