// Dual numbers with two derivative components over f64: forward-mode automatic differentiation of a whole
// integration (step-size control and switching decisions use the value only, so the derivatives are those of the
// numerical solution with frozen decisions).
use crate::num_core::real::{Field, Real};
use std::fmt;
use std::ops::{Add, Div, Mul, Neg, Sub};

#[derive(Clone, Copy, Debug)]
pub struct Dual2 {
    pub v: f64,
    pub d: [f64; 2],
}

impl Dual2 {
    pub fn seed(v: f64, k: usize) -> Dual2 {
        let mut d = [0.0; 2];
        d[k] = 1.0;
        Dual2 { v, d }
    }
    #[inline(always)]
    fn c(v: f64) -> Dual2 {
        Dual2 { v, d: [0.0; 2] }
    }
}

impl Add for Dual2 {
    type Output = Dual2;
    #[inline(always)]
    fn add(self, o: Dual2) -> Dual2 {
        Dual2 { v: self.v + o.v, d: [self.d[0] + o.d[0], self.d[1] + o.d[1]] }
    }
}
impl Sub for Dual2 {
    type Output = Dual2;
    #[inline(always)]
    fn sub(self, o: Dual2) -> Dual2 {
        Dual2 { v: self.v - o.v, d: [self.d[0] - o.d[0], self.d[1] - o.d[1]] }
    }
}
impl Mul for Dual2 {
    type Output = Dual2;
    #[inline(always)]
    fn mul(self, o: Dual2) -> Dual2 {
        Dual2 { v: self.v * o.v, d: [self.d[0] * o.v + self.v * o.d[0], self.d[1] * o.v + self.v * o.d[1]] }
    }
}
impl Div for Dual2 {
    type Output = Dual2;
    #[inline(always)]
    fn div(self, o: Dual2) -> Dual2 {
        let q = self.v / o.v;
        Dual2 { v: q, d: [(self.d[0] - q * o.d[0]) / o.v, (self.d[1] - q * o.d[1]) / o.v] }
    }
}
impl Neg for Dual2 {
    type Output = Dual2;
    #[inline(always)]
    fn neg(self) -> Dual2 {
        Dual2 { v: -self.v, d: [-self.d[0], -self.d[1]] }
    }
}
impl PartialEq for Dual2 {
    fn eq(&self, o: &Dual2) -> bool {
        self.v == o.v
    }
}
impl PartialOrd for Dual2 {
    fn partial_cmp(&self, o: &Dual2) -> Option<std::cmp::Ordering> {
        self.v.partial_cmp(&o.v)
    }
}
impl fmt::Display for Dual2 {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "{}", self.v)
    }
}

impl Field for Dual2 {
    #[inline(always)]
    fn from_f64(x: f64) -> Dual2 {
        Dual2::c(x)
    }
    #[inline(always)]
    fn sqrt(&self) -> Dual2 {
        let r = self.v.sqrt();
        let k = 0.5 / r;
        Dual2 { v: r, d: [k * self.d[0], k * self.d[1]] }
    }
    #[inline(always)]
    fn ln(&self) -> Dual2 {
        Dual2 { v: self.v.ln(), d: [self.d[0] / self.v, self.d[1] / self.v] }
    }
    fn pi() -> Dual2 {
        Dual2::c(std::f64::consts::PI)
    }
}

impl Real for Dual2 {
    #[inline(always)]
    fn to_f64(&self) -> f64 {
        self.v
    }
    #[inline(always)]
    fn abs(&self) -> Dual2 {
        if self.v < 0.0 {
            -*self
        } else {
            *self
        }
    }
    fn epsilon() -> f64 {
        f64::EPSILON / 2.0
    }
    fn to_decimal(&self) -> String {
        format!("{:.17e}", self.v)
    }
    fn type_name() -> String {
        "dual2(f64)".to_string()
    }
    fn parse_decimal(s: &str) -> Dual2 {
        Dual2::c(s.trim().parse::<f64>().expect("not a decimal number"))
    }
    fn value(&self) -> Dual2 {
        Dual2::c(self.v)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn derivatives() {
        let x = Dual2::seed(2.0, 0);
        let y = Dual2::seed(3.0, 1);
        let f = (x * y + x / y).sqrt().ln();
        // f = ln sqrt(xy + x/y): df/dx = (y + 1/y) / (2 (xy + x/y)), df/dy = (x - x/y^2) / (2 (xy + x/y))
        let g = 2.0 * 3.0 + 2.0 / 3.0;
        assert!((f.d[0] - (3.0 + 1.0 / 3.0) / (2.0 * g)).abs() < 1e-15);
        assert!((f.d[1] - (2.0 - 2.0 / 9.0) / (2.0 * g)).abs() < 1e-15);
    }
}
