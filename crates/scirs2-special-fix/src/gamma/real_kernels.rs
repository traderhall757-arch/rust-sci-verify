//! `scirs2_special`'s double-double arithmetic, and its beta function where a + b overflows.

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

/// ln B(a, b) for positive a and b whose sum overflows: the smaller one is above 1e291, and the
/// logarithms are far below the last digit of −a ln(1 + b/a) − b ln(1 + a/b).
#[rustfmt::skip]
pub(crate) fn betaln_beyond_range(a: f64, b: f64) -> f64 {
    -a * (b / a).ln_1p() - b * (a / b).ln_1p()
}
