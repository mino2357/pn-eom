// Multiple-precision binary floating point (wrapper around dashu-float, pure Rust).
//
// The working precision is global: set it once with `Mp::set_digits(n)` before creating any number (default: 100
// decimal digits).  Every value carries exactly that precision.
use crate::num_core::real::{Field, Real};
use dashu_base::SquareRoot;
use dashu_float::round::mode::HalfAway;
use dashu_float::FBig;
use std::cmp::Ordering;
use std::convert::TryFrom;
use std::fmt;
use std::ops::{Add, Div, Mul, Neg, Sub};
use std::sync::atomic::{AtomicUsize, Ordering as AtomicOrdering};

type B = FBig<HalfAway, 2>;

// precision in bits (333 bits = 100 decimal digits, plus guard bits)
static BITS: AtomicUsize = AtomicUsize::new(341);

#[derive(Clone, Debug)]
pub struct Mp(pub B);

#[inline(always)]
fn bits() -> usize {
    BITS.load(AtomicOrdering::Relaxed)
}

impl Mp {
    pub fn set_digits(digits: usize) {
        BITS.store((digits as f64 * 3.3219280948873626).ceil() as usize + 8, AtomicOrdering::Relaxed);
    }

    pub fn digits() -> usize {
        ((bits() - 8) as f64 / 3.3219280948873626 + 1.0e-9).floor() as usize
    }

    #[inline(always)]
    fn wrap(x: B) -> Mp {
        if x.precision() == bits() {
            Mp(x)
        } else {
            Mp(x.with_precision(bits()).value())
        }
    }

    // arctan(1/n) = sum_k (-1)^k / ((2k+1) n^(2k+1))
    fn atan_inv(n: i64) -> Mp {
        let n2 = Mp::int(n * n);
        let mut power = Mp::one() / Mp::int(n);
        let mut sum = power.clone();
        let mut k: i64 = 1;
        let eps = 2.0f64.powi(-(bits() as i32) - 4);
        loop {
            power = power / n2.clone();
            let term = power.clone() / Mp::int(2 * k + 1);
            if term.to_f64().abs() < eps * 1.0e-300 || term.0.repr().is_zero() {
                break;
            }
            // compare exponents rather than f64 values (terms underflow f64 long before they stop mattering)
            let small = (term.clone() / sum.clone()).abs() < Mp::ulp();
            sum = if k % 2 == 1 { sum - term } else { sum + term };
            if small {
                break;
            }
            k += 1;
        }
        sum
    }

    // 2^-(bits + 2)
    fn ulp() -> Mp {
        let mut x = Mp::one();
        let half = Mp::one() / Mp::int(2);
        // repeated squaring of 1/2
        let mut e = bits() + 2;
        let mut base = half;
        while e > 0 {
            if e & 1 == 1 {
                x = x * base.clone();
            }
            base = base.clone() * base;
            e >>= 1;
        }
        x
    }
}

impl Add for Mp {
    type Output = Mp;
    #[inline(always)]
    fn add(self, o: Mp) -> Mp {
        Mp::wrap(self.0 + o.0)
    }
}
impl Sub for Mp {
    type Output = Mp;
    #[inline(always)]
    fn sub(self, o: Mp) -> Mp {
        Mp::wrap(self.0 - o.0)
    }
}
impl Mul for Mp {
    type Output = Mp;
    #[inline(always)]
    fn mul(self, o: Mp) -> Mp {
        Mp::wrap(self.0 * o.0)
    }
}
impl Div for Mp {
    type Output = Mp;
    #[inline(always)]
    fn div(self, o: Mp) -> Mp {
        Mp::wrap(self.0 / o.0)
    }
}
impl Neg for Mp {
    type Output = Mp;
    #[inline(always)]
    fn neg(self) -> Mp {
        Mp(-self.0)
    }
}

impl PartialEq for Mp {
    fn eq(&self, o: &Mp) -> bool {
        self.0 == o.0
    }
}
impl PartialOrd for Mp {
    fn partial_cmp(&self, o: &Mp) -> Option<Ordering> {
        self.0.partial_cmp(&o.0)
    }
}

impl Field for Mp {
    fn from_f64(x: f64) -> Mp {
        Mp(B::try_from(x).expect("finite number").with_precision(bits()).value())
    }
    fn sqrt(&self) -> Mp {
        Mp::wrap(SquareRoot::sqrt(&self.0))
    }
    fn ln(&self) -> Mp {
        Mp::wrap(self.0.ln())
    }
    fn pi() -> Mp {
        // Machin: pi = 16 arctan(1/5) - 4 arctan(1/239)
        Mp::int(16) * Mp::atan_inv(5) - Mp::int(4) * Mp::atan_inv(239)
    }
}

impl Real for Mp {
    fn to_f64(&self) -> f64 {
        self.0.to_f64().value()
    }
    fn abs(&self) -> Mp {
        if self.0.repr().sign() == dashu_base::Sign::Negative {
            Mp(-self.0.clone())
        } else {
            self.clone()
        }
    }
    fn epsilon() -> f64 {
        2.0f64.powi(-(bits() as i32))
    }
    fn to_decimal(&self) -> String {
        let d = self.0.to_decimal().value();
        format!("{:e}", d.with_precision(Mp::digits() + 2).value())
    }
    fn type_name() -> String {
        format!("mp{}", Mp::digits())
    }
}

impl fmt::Display for Mp {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "{}", self.to_decimal())
    }
}

#[cfg(test)]
pub mod tests {
    use super::Mp;
    use crate::num_core::real::{Field, Real};

    #[test]
    fn hundred_digits() {
        assert_eq!(Mp::digits(), 100);
        // pi and sqrt(2) to 100 digits (reference digits: OEIS A000796, A002193)
        let pi = Mp::pi().to_decimal();
        assert!(pi.starts_with("3.1415926535897932384626433832795028841971693993751058209749445923078164062862089986280348253421170679"), "{}", pi);
        let s = Mp::int(2).sqrt().to_decimal();
        assert!(s.starts_with("1.414213562373095048801688724209698078569671875376948073176679737990732478462107038850387534327641572"), "{}", s);
        // ln 2 (A002162)
        let l = Mp::int(2).ln().to_decimal();
        assert!(l.starts_with("6.93147180559945309417232121458176568075500134360255254120680009493393621969694715605863326996418687") && l.ends_with("e-1"), "{}", l);
        // parsing and arithmetic: (1/3) * 3 = 1 to 99 digits
        let third = Mp::parse_decimal("0.3333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333");
        assert!(((third * Mp::int(3) - Mp::one()).to_f64()).abs() < 1.0e-99);
        assert!((Mp::ratio(1, 3) * Mp::int(3) - Mp::one()).to_f64().abs() < 1.0e-99);
    }
}
