// Double-double arithmetic: a number is the unevaluated sum hi + lo of two f64 with |lo| <= ulp(hi)/2,
// about 106 bits (31 decimal digits).
//
// Error-free transformations: Knuth's two-sum and the product with a fused multiply-add
// (T. J. Dekker, Numer. Math. 18, 224 (1971); Y. Hida, X. S. Li, D. H. Bailey, "Algorithms for quad-double precision
// floating point arithmetic", Proc. 15th IEEE Symp. Computer Arithmetic (2001)).
use crate::num_core::real::{Field, Real};
use std::cmp::Ordering;
use std::fmt;
use std::ops::{Add, Div, Mul, Neg, Sub};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DD {
    pub hi: f64,
    pub lo: f64,
}

#[inline(always)]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bb = s - a;
    (s, (a - (s - bb)) + (b - bb))
}

// requires |a| >= |b|
#[inline(always)]
fn quick_two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    (s, b - (s - a))
}

#[inline(always)]
fn two_prod(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    (p, a.mul_add(b, -p))
}

impl DD {
    pub const LN2: DD = DD {
        hi: 6.931471805599452862e-01,
        lo: 2.319046813846299558e-17,
    };
    pub const PI: DD = DD {
        hi: 3.141592653589793116e+00,
        lo: 1.224646799147353207e-16,
    };

    #[inline(always)]
    pub fn new(hi: f64, lo: f64) -> DD {
        DD { hi, lo }
    }

    #[inline(always)]
    fn mul_f64(self, b: f64) -> DD {
        let (p, e) = two_prod(self.hi, b);
        let (hi, lo) = quick_two_sum(p, e + self.lo * b);
        DD { hi, lo }
    }

    // multiplication by a power of two (exact)
    #[inline(always)]
    fn ldexp(self, k: i32) -> DD {
        let f = 2.0f64.powi(k);
        DD {
            hi: self.hi * f,
            lo: self.lo * f,
        }
    }

    // exp(x): reduce by k ln 2, divide by 512, Taylor series, square nine times
    pub fn exp(self) -> DD {
        if self.hi == 0.0 {
            return DD::new(1.0, 0.0);
        }
        let k = (self.hi / DD::LN2.hi).round();
        let r = (self - DD::LN2.mul_f64(k)).ldexp(-9);
        // exp(r) - 1 = r + r^2/2! + ...
        let mut term = r;
        let mut sum = r;
        for i in 2..40 {
            term = term * r / DD::new(i as f64, 0.0);
            sum = sum + term;
            if term.hi.abs() < 1.0e-36 * sum.hi.abs() {
                break;
            }
        }
        // (1 + s)^2 - 1 = 2 s + s^2, nine times
        for _ in 0..9 {
            sum = sum.ldexp(1) + sum * sum;
        }
        (sum + DD::new(1.0, 0.0)).ldexp(k as i32)
    }
}

impl Add for DD {
    type Output = DD;
    #[inline(always)]
    fn add(self, b: DD) -> DD {
        let (s1, s2) = two_sum(self.hi, b.hi);
        let (t1, t2) = two_sum(self.lo, b.lo);
        let (s1, s2) = quick_two_sum(s1, s2 + t1);
        let (hi, lo) = quick_two_sum(s1, s2 + t2);
        DD { hi, lo }
    }
}

impl Neg for DD {
    type Output = DD;
    #[inline(always)]
    fn neg(self) -> DD {
        DD {
            hi: -self.hi,
            lo: -self.lo,
        }
    }
}

impl Sub for DD {
    type Output = DD;
    #[inline(always)]
    fn sub(self, b: DD) -> DD {
        self + (-b)
    }
}

impl Mul for DD {
    type Output = DD;
    #[inline(always)]
    fn mul(self, b: DD) -> DD {
        let (p, e) = two_prod(self.hi, b.hi);
        let e = e + (self.hi * b.lo + self.lo * b.hi);
        let (hi, lo) = quick_two_sum(p, e);
        DD { hi, lo }
    }
}

impl Div for DD {
    type Output = DD;
    #[inline(always)]
    fn div(self, b: DD) -> DD {
        // three quotient digits
        let q1 = self.hi / b.hi;
        let r = self - b.mul_f64(q1);
        let q2 = r.hi / b.hi;
        let r = r - b.mul_f64(q2);
        let q3 = r.hi / b.hi;
        let (q1, q2) = quick_two_sum(q1, q2);
        DD { hi: q1, lo: q2 } + DD { hi: q3, lo: 0.0 }
    }
}

impl PartialOrd for DD {
    #[inline(always)]
    fn partial_cmp(&self, o: &DD) -> Option<Ordering> {
        match self.hi.partial_cmp(&o.hi) {
            Some(Ordering::Equal) => self.lo.partial_cmp(&o.lo),
            x => x,
        }
    }
}

impl Field for DD {
    #[inline(always)]
    fn from_f64(x: f64) -> DD {
        DD { hi: x, lo: 0.0 }
    }

    #[inline(always)]
    fn sqrt(&self) -> DD {
        // Karp's trick: sqrt(a) = a x + [a - (a x)^2] x / 2,  x = 1/sqrt(a) in double precision
        if self.hi == 0.0 {
            return DD::new(0.0, 0.0);
        }
        let x = 1.0 / self.hi.sqrt();
        let ax = self.hi * x;
        let (p, e) = two_prod(ax, ax);
        let d = (*self - DD { hi: p, lo: e }).hi * (x * 0.5);
        let (hi, lo) = two_sum(ax, d);
        DD { hi, lo }
    }

    fn ln(&self) -> DD {
        // two Newton steps for exp(y) = a, starting from the double-precision logarithm
        let mut y = DD::new(self.hi.ln(), 0.0);
        for _ in 0..2 {
            y = y + *self * (-y).exp() - DD::new(1.0, 0.0);
        }
        y
    }

    #[inline(always)]
    fn pi() -> DD {
        DD::PI
    }

    #[inline(always)]
    fn mul_ratio(&self, p: i64, q: i64) -> DD {
        let x = self.mul_f64(p as f64);
        if q == 1 {
            x
        } else if q & (q - 1) == 0 && q > 0 {
            let f = 1.0 / q as f64;
            DD {
                hi: x.hi * f,
                lo: x.lo * f,
            }
        } else {
            x / DD::from_f64(q as f64)
        }
    }
}

impl Real for DD {
    #[inline(always)]
    fn to_f64(&self) -> f64 {
        self.hi + self.lo
    }
    #[inline(always)]
    fn abs(&self) -> DD {
        if self.hi < 0.0 {
            -*self
        } else {
            *self
        }
    }
    fn epsilon() -> f64 {
        // 2^-105
        2.465190328815662e-32
    }
    fn to_decimal(&self) -> String {
        // 32 significant digits by repeated multiplication by ten
        let mut x = *self;
        if x.hi == 0.0 {
            return "0.0e0".to_string();
        }
        let neg = x.hi < 0.0;
        if neg {
            x = -x;
        }
        let ten = DD::from_f64(10.0);
        let mut e = x.hi.log10().floor() as i32;
        let mut p = DD::from_f64(1.0);
        for _ in 0..e.abs() {
            p = p * ten;
        }
        x = if e >= 0 { x / p } else { x * p };
        while x.hi >= 10.0 {
            x = x / ten;
            e += 1;
        }
        while x.hi < 1.0 {
            x = x * ten;
            e -= 1;
        }
        let nd = 32;
        let mut digits: Vec<i32> = Vec::with_capacity(nd + 1);
        for _ in 0..=nd {
            let d = x.hi.floor();
            digits.push(d as i32);
            x = (x - DD::from_f64(d)) * ten;
        }
        // fix up digits outside 0..9 (the fractional part can come out slightly negative), then round
        for i in (1..=nd).rev() {
            while digits[i] < 0 {
                digits[i] += 10;
                digits[i - 1] -= 1;
            }
            while digits[i] > 9 {
                digits[i] -= 10;
                digits[i - 1] += 1;
            }
        }
        if digits[nd] >= 5 {
            digits[nd - 1] += 1;
            for i in (1..nd).rev() {
                if digits[i] > 9 {
                    digits[i] -= 10;
                    digits[i - 1] += 1;
                }
            }
        }
        if digits[0] > 9 {
            digits[0] = 1;
            for d in digits.iter_mut().skip(1) {
                *d = 0;
            }
            e += 1;
        }
        let mut s = String::new();
        if neg {
            s.push('-');
        }
        s.push_str(&digits[0].to_string());
        s.push('.');
        for d in &digits[1..nd] {
            s.push_str(&d.to_string());
        }
        s.push_str(&format!("e{}", e));
        s
    }
    fn type_name() -> String {
        "dd".to_string()
    }
}

impl fmt::Display for DD {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "{}", self.to_decimal())
    }
}

#[cfg(test)]
pub mod tests {
    use super::DD;
    use crate::num_core::real::{Field, Real};

    fn close(a: DD, b: DD, tol: f64) -> bool {
        let d = (a - b).to_f64().abs();
        d <= tol * b.to_f64().abs().max(1.0e-300)
    }

    #[test]
    fn arithmetic_identities() {
        let a = DD::from_f64(1.0) / DD::from_f64(3.0);
        let b = DD::from_f64(7.0) / DD::from_f64(11.0);
        // (a + b) - b = a,  (a b) / b = a,  a * 3 = 1
        assert!(close((a + b) - b, a, 1.0e-31));
        assert!(close((a * b) / b, a, 1.0e-31));
        assert!(close(a * DD::from_f64(3.0), DD::from_f64(1.0), 1.0e-31));
        // 1/3 is not 1/3 in double precision: the low word carries the difference
        assert!(a.lo != 0.0);
    }

    #[test]
    fn sqrt_two() {
        let two = DD::from_f64(2.0);
        let s = two.sqrt();
        assert!(close(s * s, two, 1.0e-31));
        // sqrt(2) = 1.41421356237309504880168872420969807856967...
        assert_eq!(&s.to_decimal()[..33], "1.4142135623730950488016887242097");
    }

    #[test]
    fn exp_and_ln() {
        // e = 2.71828182845904523536028747135266249775724709...
        let e = DD::from_f64(1.0).exp();
        assert_eq!(&e.to_decimal()[..32], "2.718281828459045235360287471352");
        // ln 2 and ln 10 = 2.30258509299404568401799145468436420760110148...
        assert!(close(DD::from_f64(2.0).ln(), DD::LN2, 1.0e-31));
        let l10 = DD::from_f64(10.0).ln();
        assert_eq!(&l10.to_decimal()[..32], "2.302585092994045684017991454684");
        let x = DD::from_f64(1.0) / DD::from_f64(7.0);
        assert!(close(x.ln().exp(), x, 1.0e-30));
    }

    #[test]
    fn pi_digits() {
        // pi = 3.14159265358979323846264338327950288...
        assert_eq!(&DD::PI.to_decimal()[..32], "3.141592653589793238462643383279");
        assert!(close(<DD as Field>::ratio(22, 7), DD::from_f64(22.0) / DD::from_f64(7.0), 1.0e-32));
    }
}
