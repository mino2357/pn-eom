// Number types the solvers and the right-hand sides are generic over.
//
//   Field : arithmetic, sqrt, ln (enough to evaluate a formula; implemented by f64, DD, Mp and by Jet<T, N>)
//   Real  : Field + ordering and conversion to f64 (what a step-size controller needs; f64, DD, Mp)
//
// Operators take their operands by value; generic code clones.  For f64 and DD (Copy types) a clone costs nothing.
use std::fmt::{Debug, Display};
use std::ops::{Add, Div, Mul, Neg, Sub};

pub trait Field:
    Clone
    + Debug
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
{
    fn from_f64(x: f64) -> Self;
    fn sqrt(&self) -> Self;
    fn ln(&self) -> Self;
    fn pi() -> Self;

    #[inline(always)]
    fn zero() -> Self {
        Self::from_f64(0.0)
    }
    #[inline(always)]
    fn one() -> Self {
        Self::from_f64(1.0)
    }
    // exact small integer
    #[inline(always)]
    fn int(k: i64) -> Self {
        Self::from_f64(k as f64)
    }
    // the rational number p/q, correctly rounded to the precision of the type
    #[inline(always)]
    fn ratio(p: i64, q: i64) -> Self {
        Self::int(p) / Self::int(q)
    }
    // self * p/q
    #[inline(always)]
    fn mul_ratio(&self, p: i64, q: i64) -> Self {
        if q == 1 {
            self.clone() * Self::int(p)
        } else {
            self.clone() * Self::int(p) / Self::int(q)
        }
    }
}

pub trait Real: Field + PartialOrd + Display {
    fn to_f64(&self) -> f64;
    fn abs(&self) -> Self;
    // unit roundoff of the type (2^-53 for f64)
    fn epsilon() -> f64;
    // decimal string with all the digits the type carries
    fn to_decimal(&self) -> String;
    // short name used in output file headers
    fn type_name() -> String;
    // the number without its derivative parts (identity except for dual numbers, see dual.rs); used to move a
    // derivative from one variable to another, e.g. from the time to the state, without changing any value
    fn value(&self) -> Self {
        self.clone()
    }
    // from a decimal string such as "-0.12345678901234567890123456789e-3" (all the digits the type can hold are used)
    fn parse_decimal(s: &str) -> Self {
        let s = s.trim();
        let (mant, exp10) = match s.find(|c| c == 'e' || c == 'E') {
            Some(i) => (&s[..i], s[i + 1..].parse::<i32>().expect("exponent")),
            None => (s, 0),
        };
        let neg = mant.starts_with('-');
        let ten = Self::int(10);
        let mut x = Self::zero();
        let mut scale: i32 = 0;
        let mut seen_point = false;
        for ch in mant.chars() {
            match ch {
                '-' | '+' => {}
                '.' => seen_point = true,
                d if d.is_ascii_digit() => {
                    x = x * ten.clone() + Self::int(d as i64 - '0' as i64);
                    if seen_point {
                        scale += 1;
                    }
                }
                _ => panic!("not a decimal number: {}", s),
            }
        }
        let e = exp10 - scale;
        let mut p = Self::one();
        for _ in 0..e.abs() {
            p = p * ten.clone();
        }
        x = if e >= 0 { x * p } else { x / p };
        if neg {
            -x
        } else {
            x
        }
    }
}

impl Field for f64 {
    #[inline(always)]
    fn from_f64(x: f64) -> f64 {
        x
    }
    #[inline(always)]
    fn sqrt(&self) -> f64 {
        f64::sqrt(*self)
    }
    #[inline(always)]
    fn ln(&self) -> f64 {
        f64::ln(*self)
    }
    #[inline(always)]
    fn pi() -> f64 {
        std::f64::consts::PI
    }
    #[inline(always)]
    fn ratio(p: i64, q: i64) -> f64 {
        p as f64 / q as f64
    }
    #[inline(always)]
    fn mul_ratio(&self, p: i64, q: i64) -> f64 {
        self * (p as f64 / q as f64)
    }
}

impl Real for f64 {
    #[inline(always)]
    fn to_f64(&self) -> f64 {
        *self
    }
    #[inline(always)]
    fn abs(&self) -> f64 {
        f64::abs(*self)
    }
    fn epsilon() -> f64 {
        f64::EPSILON / 2.0
    }
    fn to_decimal(&self) -> String {
        format!("{:.17e}", self)
    }
    fn type_name() -> String {
        "f64".to_string()
    }
    fn parse_decimal(s: &str) -> f64 {
        s.trim().parse::<f64>().expect("not a decimal number")
    }
}
