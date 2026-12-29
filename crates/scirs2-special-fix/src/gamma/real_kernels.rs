//! `scirs2_special`'s double-double arithmetic and its beta function of positive arguments.

use scirs2_special::{digamma as digamma_f64, gamma as gamma_f64, gammaln as lgamma_f64};

/// ln 2 split as hi + lo.
#[rustfmt::skip]
pub(crate) const LN2_HI: f64 = std::f64::consts::LN_2;

#[rustfmt::skip]
pub(crate) const LN2_LO: f64 = 2.319_046_813_846_299_6e-17;

/// ½ ln(2π) split as hi + lo.
#[rustfmt::skip]
pub(crate) const HALF_LN_2PI_HI: f64 = 0.918_938_533_204_672_8;

#[rustfmt::skip]
pub(crate) const HALF_LN_2PI_LO: f64 = -3.878_294_158_067_241_4e-17;

/// 2/3 split as hi + lo.
#[rustfmt::skip]
const TWO_THIRDS_HI: f64 = 0.666_666_666_666_666_6;

#[rustfmt::skip]
const TWO_THIRDS_LO: f64 = 3.700_743_415_417_188e-17;

/// B_2k / (2k (2k − 1)) for k = 1..8 (Stirling series of ln Γ).
#[rustfmt::skip]
const STIRLING_SERIES: [f64; 8] = [
    1.0 / 12.0,
    -1.0 / 360.0,
    1.0 / 1260.0,
    -1.0 / 1680.0,
    1.0 / 1188.0,
    -691.0 / 360_360.0,
    1.0 / 156.0,
    -3617.0 / 122_400.0,
];

/// Unevaluated sum hi + lo with |lo| ≤ ulp(hi)/2.
#[derive(Clone, Copy, Debug)]
#[rustfmt::skip]
pub(crate) struct Dd {
    pub(crate) hi: f64,
    pub(crate) lo: f64,
}

#[inline]
#[rustfmt::skip]
pub(crate) fn two_sum(a: f64, b: f64) -> Dd {
    let s = a + b;
    let bb = s - a;
    let e = (a - (s - bb)) + (b - bb);
    Dd { hi: s, lo: e }
}

#[inline]
#[rustfmt::skip]
fn quick_two_sum(a: f64, b: f64) -> Dd {
    let s = a + b;
    Dd {
        hi: s,
        lo: b - (s - a),
    }
}

#[inline]
#[rustfmt::skip]
fn two_prod(a: f64, b: f64) -> Dd {
    let p = a * b;
    Dd {
        hi: p,
        lo: a.mul_add(b, -p),
    }
}

#[rustfmt::skip]
impl Dd {
    #[inline]
    pub(crate) fn from_f64(x: f64) -> Dd {
        Dd { hi: x, lo: 0.0 }
    }

    #[inline]
    pub(crate) fn add(self, o: Dd) -> Dd {
        let s = two_sum(self.hi, o.hi);
        let t = two_sum(self.lo, o.lo);
        let r = quick_two_sum(s.hi, s.lo + t.hi);
        quick_two_sum(r.hi, r.lo + t.lo)
    }

    #[inline]
    pub(crate) fn neg(self) -> Dd {
        Dd {
            hi: -self.hi,
            lo: -self.lo,
        }
    }

    #[inline]
    pub(crate) fn sub(self, o: Dd) -> Dd {
        self.add(o.neg())
    }

    #[inline]
    pub(crate) fn mul(self, o: Dd) -> Dd {
        let p = two_prod(self.hi, o.hi);
        quick_two_sum(p.hi, p.lo + (self.hi * o.lo + self.lo * o.hi))
    }

    #[inline]
    pub(crate) fn mul_f64(self, b: f64) -> Dd {
        let p = two_prod(self.hi, b);
        quick_two_sum(p.hi, p.lo + self.lo * b)
    }

    #[inline]
    pub(crate) fn div(self, o: Dd) -> Dd {
        let q1 = self.hi / o.hi;
        let r = self.sub(o.mul_f64(q1));
        let q2 = r.hi / o.hi;
        let r = r.sub(o.mul_f64(q2));
        let q3 = r.hi / o.hi;
        let q = quick_two_sum(q1, q2);
        q.add(Dd::from_f64(q3))
    }

    #[inline]
    pub(crate) fn value(self) -> f64 {
        self.hi + self.lo
    }
}

/// x · 2^k for |k| ≤ 2100, exact whenever the result is normal.
#[rustfmt::skip]
pub(crate) fn scale_pow2(mut x: f64, mut k: i32) -> f64 {
    while k > 1000 {
        x *= f64::from_bits(((1023 + 1000) as u64) << 52);
        k -= 1000;
    }
    while k < -1000 {
        x *= f64::from_bits(((1023 - 1000) as u64) << 52);
        k += 1000;
    }
    x * f64::from_bits(((1023 + k) as u64) << 52)
}

/// 2 atanh(s) = ln((1 + s)/(1 − s)) for |s| ≤ 0.1716, s given in
/// double-double; absolute error ≲ 1e-20 |s|.
#[rustfmt::skip]
fn ln_atanh_series(s: Dd) -> Dd {
    let s2 = s.mul(s);
    // 2 atanh(s) = 2 s + s³ (2/3 + 2 s²/5 + 2 s⁴/7 + ...); the 2/3 is kept in
    // double-double, the rest (≤ 0.012) is plain f64
    let mut rest = 0.0;
    let mut k = 25.0;
    while k >= 5.0 {
        rest = rest * s2.hi + 2.0 / k;
        k -= 2.0;
    }
    rest *= s2.hi;
    let t = Dd {
        hi: TWO_THIRDS_HI,
        lo: TWO_THIRDS_LO,
    }
    .add(Dd::from_f64(rest));
    let tail = s2.mul(s).mul(t);
    Dd {
        hi: 2.0 * s.hi,
        lo: 2.0 * s.lo,
    }
    .add(tail)
}

/// ln(x) for x > 0 (normal, finite) given in double-double; absolute error
/// ≲ 1e-19 + 1e-31 |ln x|.
#[rustfmt::skip]
fn ln_dd(x: Dd) -> Dd {
    // x = 2^k m with m in [1/√2, √2)
    let mut k = x.hi.log2().round() as i32;
    let mut m_hi = scale_pow2(x.hi, -k);
    if m_hi >= std::f64::consts::SQRT_2 {
        k += 1;
        m_hi = scale_pow2(x.hi, -k);
    } else if m_hi < std::f64::consts::FRAC_1_SQRT_2 {
        k -= 1;
        m_hi = scale_pow2(x.hi, -k);
    }
    let m_lo = scale_pow2(x.lo, -k);
    // s = (m − 1)/(m + 1); m_hi − 1 is exact (Sterbenz)
    let num = Dd {
        hi: m_hi - 1.0,
        lo: 0.0,
    }
    .add(Dd::from_f64(m_lo));
    let den = two_sum(m_hi, 1.0).add(Dd::from_f64(m_lo));
    let ln_m = ln_atanh_series(num.div(den));
    let kf = f64::from(k);
    two_prod(kf, LN2_HI)
        .add(Dd::from_f64(kf * LN2_LO))
        .add(ln_m)
}

/// ln(1 + u) for u ≥ 0 given in double-double; relative error ≲ 1e-19.
#[rustfmt::skip]
fn ln1p_dd(u: Dd) -> Dd {
    if u.hi <= 0.4 {
        // ln(1 + u) = 2 atanh(u / (2 + u)), u/(2 + u) ≤ 1/6
        let den = two_sum(2.0, u.hi).add(Dd::from_f64(u.lo));
        ln_atanh_series(u.div(den))
    } else {
        ln_dd(two_sum(1.0, u.hi).add(Dd::from_f64(u.lo)))
    }
}

/// Stirling correction δ(x) = ln Γ(x) − [(x − ½) ln x − x + ½ ln 2π] for
/// x ≥ 10 (absolute error < 1e-18).
#[rustfmt::skip]
pub(crate) fn stirling_delta(x: f64) -> f64 {
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    let mut acc = 0.0;
    for &c in STIRLING_SERIES.iter().rev() {
        acc = acc * inv2 + c;
    }
    acc * inv
}

/// exp(e) for e given in double-double.
#[inline]
#[rustfmt::skip]
fn exp_dd(e: Dd) -> f64 {
    e.hi.exp() * (1.0 + e.lo)
}

/// Which formula `beta_parts` used.
#[rustfmt::skip]
enum BetaParts {
    /// Both arguments below 10: B = Γ(b) · Γ(a) / Γ(c), with the rounding of
    /// c = a + b corrected to first order (`corr` = c_lo ψ(c_hi)).
    Small {
        a: f64,
        b: f64,
        c_hi: f64,
        corr: f64,
    },
    /// a < 10 ≤ b: ln B = ln Γ(a) + d, d in double-double.
    Mixed { a: f64, d: Dd },
    /// Both ≥ 10: ln B = e, e in double-double.
    Large { e: Dd },
}

/// Classifies (a, b) (both positive and finite, a ≤ b) and builds the
/// pieces of B(a, b).
#[rustfmt::skip]
fn beta_parts(a: f64, b: f64) -> BetaParts {
    let c = two_sum(a, b);
    if c.hi == f64::INFINITY {
        // Where the sum overflows, a is above 1e291 and the logarithms are far below the last digit of
        // ln B = -a ln(1 + b/a) - b ln(1 + a/b).
        let e = -a * (b / a).ln_1p() - b * (a / b).ln_1p();
        return BetaParts::Large { e: Dd::from_f64(e) };
    }
    if b < 10.0 {
        // (c.lo = 0 whenever c is tiny, so ψ(c) = −∞ is never multiplied)
        let corr = if c.lo == 0.0 {
            0.0
        } else {
            c.lo * digamma_f64(c.hi)
        };
        return BetaParts::Small {
            a,
            b,
            c_hi: c.hi,
            corr,
        };
    }
    // ln Γ(b) − ln Γ(c) = −(b − ½) ln(1 + a/b) − a ln c + a + δ(b) − δ(c)
    let ratio = Dd::from_f64(a).div(Dd::from_f64(b));
    let l1p = ln1p_dd(ratio);
    let ln_c = ln_dd(c);
    let b_half = two_sum(b, -0.5);
    // δ(c_hi + c_lo) ≈ δ(c_hi) + c_lo δ'(c_hi)
    let delta_c = stirling_delta(c.hi) + c.lo * stirling_delta_deriv(c.hi);
    let corr = stirling_delta(b) - delta_c;
    if a < 10.0 {
        let d = b_half
            .mul(l1p)
            .neg()
            .sub(ln_c.mul_f64(a))
            .add(Dd::from_f64(a))
            .add(Dd::from_f64(corr));
        return BetaParts::Mixed { a, d };
    }
    // ln B = (a − ½) ln(a/c) − (b − ½) ln(1 + a/b) − ½ ln c + ½ ln 2π
    //        + δ(a) + δ(b) − δ(c)
    let a_over_c = Dd::from_f64(a).div(c);
    let ln_a_over_c = ln_dd(a_over_c);
    let a_half = two_sum(a, -0.5);
    let e = a_half
        .mul(ln_a_over_c)
        .sub(b_half.mul(l1p))
        .sub(ln_c.mul_f64(0.5))
        .add(Dd {
            hi: HALF_LN_2PI_HI,
            lo: HALF_LN_2PI_LO,
        })
        .add(Dd::from_f64(stirling_delta(a) + corr));
    BetaParts::Large { e }
}

/// δ'(x) ≈ −1/(12 x²): derivative of the Stirling correction, used for the
/// first-order correction of δ(c_hi + c_lo) (c_lo δ' is below 1e-17 anyway).
#[inline]
#[rustfmt::skip]
fn stirling_delta_deriv(x: f64) -> f64 {
    -1.0 / (12.0 * x * x)
}

/// (min, max) of the two arguments.
#[inline]
#[rustfmt::skip]
fn ordered(a: f64, b: f64) -> (f64, f64) {
    if a <= b {
        (a, b)
    } else {
        (b, a)
    }
}

/// B(a, b) for a, b > 0 in double precision (no intermediate overflow;
/// overflow / underflow only where the true value does).
#[rustfmt::skip]
pub(crate) fn beta_positive(a: f64, b: f64) -> f64 {
    let (a, b) = ordered(a, b);
    if b == f64::INFINITY {
        return 0.0;
    }
    match beta_parts(a, b) {
        BetaParts::Small { a, b, c_hi, corr } => {
            // a ≤ b < 10: Γ(b)/Γ(c) ≤ 1-ish, Γ(a) carries the 1/a growth
            let ga = gamma_f64(a);
            if ga.is_infinite() {
                // a < 5.6e-309, so Γ(a) = 1/a to double precision
                if gamma_f64(b).is_infinite() {
                    // both tiny: B = (a + b)/(ab) = 1/a + 1/b (≥ f64::MAX)
                    return 1.0 / a + 1.0 / b;
                }
                return ((gamma_f64(b) / gamma_f64(c_hi)) / a) / (1.0 + corr);
            }
            let gc = gamma_f64(c_hi);
            (ga * (gamma_f64(b) / gc)) / (1.0 + corr)
        }
        BetaParts::Mixed { a, d } => gamma_f64(a) * exp_dd(d),
        BetaParts::Large { e } => exp_dd(e),
    }
}

/// ln B(a, b) for a, b > 0 in double precision.
#[rustfmt::skip]
pub(crate) fn betaln_positive(a: f64, b: f64) -> f64 {
    let (a, b) = ordered(a, b);
    if b == f64::INFINITY {
        return f64::NEG_INFINITY;
    }
    match beta_parts(a, b) {
        BetaParts::Small { a, b, c_hi, corr } => {
            lgamma_f64(a) + lgamma_f64(b) - lgamma_f64(c_hi) - corr
        }
        BetaParts::Mixed { a, d } => Dd::from_f64(lgamma_f64(a)).add(d).value(),
        BetaParts::Large { e } => e.value(),
    }
}
