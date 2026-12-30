//! Exact-rational rotation by Pythagorean-triple angles, plus the exact/non-exact
//! boundary analysis.
//!
//! A rotation by angle θ with cos θ = a/c, sin θ = b/c for a primitive Pythagorean
//! triple (a, b, c) (so a² + b² = c²) maps an integer/rational vector (x, y) to
//! (x', y') = ((a·x − b·y)/c, (b·x + a·y)/c).
//!
//! which is an **exact rational** vector (no floating point). The norm is preserved
//! *exactly* because (a·x − b·y)² + (b·x + a·y)² = c²·(x² + y²) — an algebraic identity
//! that follows from a² + b² = c² \[proved\]. This is the honest "exact rational" claim:
//! the rotation map is exact on ℚ², **not** exact in dyadic/binary fixed point.
//!
//! ## The exact / non-exact boundary \[proved\]
//!
//! **No exact non-axis *dyadic* rotation exists.** Suppose cos θ = a/c, sin θ = b/c are
//! dyadic rationals with common denominator c = 2^k (i.e. exactly representable in finite
//! binary). Then a² + b² = 4^k. Modulo 4, squares are 0 or 1, so a² + b² ≡ 0 (mod 4)
//! forces a and b **both even**; write a = 2a′, b = 2b′, giving a′² + b′² = 4^(k−1).
//! Descending inductively to k = 0 yields a′² + b′² = 1, whose only solutions are
//! {a′, b′} = {±1, 0} or {0, ±1} — the **axis** rotations (0, π/2, π, 3π/2). Therefore
//! every rotation representable in dyadic fixed point is an axis rotation; every non-axis
//! rotation has an irrational sin/cos and cannot be exact in any finite dyadic format.
//! (This is the same parity/descent argument gridclaw's exact-math-lab measured by
//! k = 0..12 enumeration: 4 axis solutions per k, 0 non-axis.)
//!
//! The Pythagorean-triple module is the *complementary* exact construction: it makes the
//! rotation exact over ℚ by paying a rational (non-dyadic) denominator c.

/// A reduced rational number (den > 0, num/den in lowest terms, sign in num).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Rational {
    /// Numerator (holds the sign).
    pub num: i64,
    /// Positive denominator (reduced, gcd(num, den) = 1).
    pub den: u64,
}

impl Rational {
    /// Build a reduced rational. den == 0 returns None.
    pub fn new(num: i64, den: i64) -> Option<Self> {
        if den == 0 {
            return None;
        }
        let (n, d) = if den < 0 {
            (-(num as i128), -(den as i128))
        } else {
            (num as i128, den as i128)
        };
        let g = gcd_unsigned(n.unsigned_abs(), d as u128) as i128;
        Some(Rational {
            num: (n / g) as i64,
            den: (d / g) as u64,
        })
    }
}

/// Greatest common divisor of two non-negative magnitudes.
fn gcd_unsigned(a: u128, b: u128) -> u128 {
    let (mut a, mut b) = (a, b);
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// A Pythagorean triple (a, b, c) with a² + b² = c², a = c·cos θ, b = c·sin θ.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PythagTriple {
    /// c·cos θ.
    pub a: i64,
    /// c·sin θ.
    pub b: i64,
    /// Hypotenuse.
    pub c: i64,
}

/// 3-4-5.
pub const T_3_4_5: PythagTriple = PythagTriple { a: 3, b: 4, c: 5 };
/// 5-12-13.
pub const T_5_12_13: PythagTriple = PythagTriple { a: 5, b: 12, c: 13 };
/// 8-15-17.
pub const T_8_15_17: PythagTriple = PythagTriple { a: 8, b: 15, c: 17 };
/// 7-24-25.
pub const T_7_24_25: PythagTriple = PythagTriple { a: 7, b: 24, c: 25 };
/// 20-21-29.
pub const T_20_21_29: PythagTriple = PythagTriple {
    a: 20,
    b: 21,
    c: 29,
};
/// 9-40-41.
pub const T_9_40_41: PythagTriple = PythagTriple { a: 9, b: 40, c: 41 };

/// All pinned primitive triples.
pub const TRIPLES: [PythagTriple; 6] = [
    T_3_4_5, T_5_12_13, T_8_15_17, T_7_24_25, T_20_21_29, T_9_40_41,
];

/// Rotate an integer vector (x, y) by t, exactly as reduced rationals.
///
/// (x', y') = ((a·x − b·y)/c, (b·x + a·y)/c), each reduced to lowest terms.
pub fn rotate_i64(x: i64, y: i64, t: PythagTriple) -> (Rational, Rational) {
    let n1 = (t.a as i128) * (x as i128) - (t.b as i128) * (y as i128);
    let n2 = (t.b as i128) * (x as i128) + (t.a as i128) * (y as i128);
    let g1 = gcd_unsigned(n1.unsigned_abs(), t.c as u128) as i128;
    let g2 = gcd_unsigned(n2.unsigned_abs(), t.c as u128) as i128;
    (
        Rational {
            num: (n1 / g1) as i64,
            den: (t.c as u64) / (g1 as u64),
        },
        Rational {
            num: (n2 / g2) as i64,
            den: (t.c as u64) / (g2 as u64),
        },
    )
}

/// Rotate a half-integer vector (x/2, y/2) (odd numerators) by t, exactly.
///
/// Equivalent to rotate_i64(x, y, t) with both components divided by 2 afterwards.
pub fn rotate_half(x: i64, y: i64, t: PythagTriple) -> (Rational, Rational) {
    let n1 = (t.a as i128) * (x as i128) - (t.b as i128) * (y as i128);
    let n2 = (t.b as i128) * (x as i128) + (t.a as i128) * (y as i128);
    let d = 2i128 * (t.c as i128);
    let g1 = gcd_unsigned(n1.unsigned_abs(), d as u128) as i128;
    let g2 = gcd_unsigned(n2.unsigned_abs(), d as u128) as i128;
    (
        Rational {
            num: (n1 / g1) as i64,
            den: (d as u64) / (g1 as u64),
        },
        Rational {
            num: (n2 / g2) as i64,
            den: (d as u64) / (g2 as u64),
        },
    )
}

/// Exact check: is the rotated norm² equal to the input norm²? Uses i128 cross-products,
/// so it is an exact identity check, not a tolerance check [proved for primitive triples].
pub fn norm2_preserved(x: i64, y: i64, out: (Rational, Rational)) -> bool {
    let (p1, p2) = out;
    let a = (p1.num as i128) * (p2.den as i128);
    let b = (p2.num as i128) * (p1.den as i128);
    let lhs = a * a + b * b;
    let rhs = ((x as i128) * (x as i128) + (y as i128) * (y as i128))
        * (p1.den as i128)
        * (p1.den as i128)
        * (p2.den as i128)
        * (p2.den as i128);
    lhs == rhs
}

/// Enumerate integer solutions of a² + b² = 4^k with |a|, |b| ≤ 2^k.
///
/// Returns (axis, non_axis) counts. The descent argument above proves non_axis == 0 for
/// every k \[proved\]; this is the executable cross-check gridclaw reported for k = 0..12.
pub fn dyadic_solutions(k: u32) -> (u64, u64) {
    let bound = 1i64 << k; // 2^k
    let rhs = 1i128 << (2 * k); // 4^k
    let mut axis = 0u64;
    let mut non_axis = 0u64;
    for a in -bound..=bound {
        let a2 = (a as i128) * (a as i128);
        let b2 = rhs - a2;
        if b2 < 0 {
            continue;
        }
        let b = isqrt(b2);
        if b * b == b2 && b <= (bound as i128) {
            if b == 0 {
                axis += 1; // (a, 0), a != 0
            } else if a == 0 {
                axis += 2; // (0, +-b)
            } else {
                non_axis += 2; // (a, +-b), both non-zero
            }
        }
    }
    (axis, non_axis)
}

/// Integer square root (floor) of a non-negative i128.
fn isqrt(n: i128) -> i128 {
    if n < 2 {
        return n;
    }
    let mut x = n;
    let mut y = (x + 1) >> 1;
    while y < x {
        x = y;
        y = (x + n / x) >> 1;
    }
    x
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn triples_are_pythagorean() {
        for t in TRIPLES {
            assert_eq!(
                (t.a as i128) * (t.a as i128) + (t.b as i128) * (t.b as i128),
                (t.c as i128) * (t.c as i128)
            );
        }
    }

    #[test]
    fn rotate_3_4_5_preserves_norm_exactly() {
        for &(x, y) in &[(1i64, 0i64), (0, 1), (3, 4), (-7, 12), (100, 1), (0, 0)] {
            let out = rotate_i64(x, y, T_3_4_5);
            assert!(norm2_preserved(x, y, out), "({x},{y}) -> {out:?}");
        }
    }

    #[test]
    fn rotate_3_4_5_known_values() {
        let out = rotate_i64(1, 0, T_3_4_5);
        assert_eq!(out.0, Rational::new(3, 5).unwrap());
        assert_eq!(out.1, Rational::new(4, 5).unwrap());
    }

    #[test]
    fn dyadic_non_axis_is_empty() {
        for k in 0..=12u32 {
            let (axis, non_axis) = dyadic_solutions(k);
            assert_eq!(axis, 4, "k={k}");
            assert_eq!(non_axis, 0, "k={k}");
        }
    }
}
