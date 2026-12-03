// Truncated Taylor series in one variable (Taylor-mode automatic differentiation).
//
// Jet<T, N> holds c[0] + c[1] t + ... + c[N-1] t^(N-1).  Evaluating a formula on jets of its arguments gives the Taylor
// coefficients of the formula along the curve, so the k-th time derivative is k! c[k].  The cost grows like N^2 per
// multiplication (not exponentially in the order, as nested differentiation would).
use crate::num_core::real::Field;
use std::ops::{Add, Div, Mul, Neg, Sub};

#[derive(Clone, Debug)]
pub struct Jet<T, const N: usize> {
    pub c: [T; N],
}

impl<T: Field, const N: usize> Jet<T, N> {
    #[inline(always)]
    pub fn constant(x: T) -> Self {
        let mut c: [T; N] = std::array::from_fn(|_| T::zero());
        c[0] = x;
        Jet { c }
    }

    // from Taylor coefficients (missing ones are zero)
    #[inline(always)]
    pub fn from_coeffs(co: &[T]) -> Self {
        Jet {
            c: std::array::from_fn(|i| if i < co.len() { co[i].clone() } else { T::zero() }),
        }
    }
}

// The arithmetic is deliberately not inlined: the generated right-hand sides are single functions with some 15000
// jet operations, and inlining every one of them makes the compiler take tens of minutes.
impl<T: Field, const N: usize> Add for Jet<T, N> {
    type Output = Self;
    #[inline(never)]
    fn add(self, o: Self) -> Self {
        Jet {
            c: std::array::from_fn(|i| self.c[i].clone() + o.c[i].clone()),
        }
    }
}

impl<T: Field, const N: usize> Sub for Jet<T, N> {
    type Output = Self;
    #[inline(never)]
    fn sub(self, o: Self) -> Self {
        Jet {
            c: std::array::from_fn(|i| self.c[i].clone() - o.c[i].clone()),
        }
    }
}

impl<T: Field, const N: usize> Neg for Jet<T, N> {
    type Output = Self;
    #[inline(never)]
    fn neg(self) -> Self {
        Jet {
            c: std::array::from_fn(|i| -self.c[i].clone()),
        }
    }
}

impl<T: Field, const N: usize> Mul for Jet<T, N> {
    type Output = Self;
    #[inline(never)]
    fn mul(self, o: Self) -> Self {
        Jet {
            c: std::array::from_fn(|k| {
                let mut s = self.c[0].clone() * o.c[k].clone();
                for i in 1..=k {
                    s = s + self.c[i].clone() * o.c[k - i].clone();
                }
                s
            }),
        }
    }
}

impl<T: Field, const N: usize> Div for Jet<T, N> {
    type Output = Self;
    #[inline(never)]
    fn div(self, o: Self) -> Self {
        // q o = self  =>  q_k = (self_k - sum_{i<k} q_i o_{k-i}) / o_0
        let inv = T::one() / o.c[0].clone();
        let mut q: [T; N] = std::array::from_fn(|_| T::zero());
        for k in 0..N {
            let mut s = self.c[k].clone();
            for i in 0..k {
                s = s - q[i].clone() * o.c[k - i].clone();
            }
            q[k] = s * inv.clone();
        }
        Jet { c: q }
    }
}

impl<T: Field, const N: usize> Field for Jet<T, N> {
    #[inline(never)]
    fn from_f64(x: f64) -> Self {
        Jet::constant(T::from_f64(x))
    }

    #[inline(never)]
    fn sqrt(&self) -> Self {
        // s^2 = self  =>  s_k = (self_k - sum_{0<i<k} s_i s_{k-i}) / (2 s_0)
        let s0 = self.c[0].sqrt();
        let inv = T::one() / (s0.clone() + s0.clone());
        let mut s: [T; N] = std::array::from_fn(|_| T::zero());
        s[0] = s0;
        for k in 1..N {
            let mut r = self.c[k].clone();
            for i in 1..k {
                r = r - s[i].clone() * s[k - i].clone();
            }
            s[k] = r * inv.clone();
        }
        Jet { c: s }
    }

    #[inline(never)]
    fn ln(&self) -> Self {
        // l' = self'/self  =>  k l_k self_0 = k self_k - sum_{0<i<k} i l_i self_{k-i}
        let inv = T::one() / self.c[0].clone();
        let mut l: [T; N] = std::array::from_fn(|_| T::zero());
        l[0] = self.c[0].ln();
        for k in 1..N {
            let mut r = self.c[k].clone() * T::int(k as i64);
            for i in 1..k {
                r = r - l[i].clone() * self.c[k - i].clone() * T::int(i as i64);
            }
            l[k] = r * inv.clone() / T::int(k as i64);
        }
        Jet { c: l }
    }

    #[inline(never)]
    fn pi() -> Self {
        Jet::constant(T::pi())
    }

    #[inline(never)]
    fn ratio(p: i64, q: i64) -> Self {
        Jet::constant(T::ratio(p, q))
    }

    #[inline(never)]
    fn mul_ratio(&self, p: i64, q: i64) -> Self {
        Jet {
            c: std::array::from_fn(|i| self.c[i].mul_ratio(p, q)),
        }
    }
}

#[cfg(test)]
pub mod tests {
    use super::Jet;
    use crate::num_core::real::Field;

    #[test]
    fn taylor_of_elementary_functions() {
        // f(t) = sqrt(1 + t) / (2 - t) + ln(3 + t^2), Taylor coefficients at t = 0 (computed by hand / series algebra):
        //   sqrt(1+t)      = 1 + t/2 - t^2/8 + t^3/16
        //   1/(2-t)        = 1/2 + t/4 + t^2/8 + t^3/16
        //   product        = 1/2 + t/2 + 3 t^2/16 + t^3/8
        //   ln(3 + t^2)    = ln 3 + t^2/3
        let t: Jet<f64, 4> = Jet::from_coeffs(&[0.0, 1.0]);
        let one: Jet<f64, 4> = Jet::one();
        let f = (one.clone() + t.clone()).sqrt() / (Jet::int(2) - t.clone()) + (Jet::int(3) + t.clone() * t).ln();
        let expect = [0.5 + 3.0f64.ln(), 0.5, 3.0 / 16.0 + 1.0 / 3.0, 1.0 / 8.0];
        for k in 0..4 {
            approx::assert_abs_diff_eq!(f.c[k], expect[k], epsilon = 1.0e-15);
        }
    }

    #[test]
    fn time_derivatives_along_a_curve() {
        // g(y) = 1/y^3 along y(t) = 2 + 3 t - t^2:  g' = -3 y'/y^4,  g'' = 12 y'^2/y^5 - 3 y''/y^4
        let y: Jet<f64, 3> = Jet::from_coeffs(&[2.0, 3.0, -1.0]);
        let g = Jet::one() / (y.clone() * y.clone() * y);
        approx::assert_abs_diff_eq!(g.c[0], 0.125, epsilon = 1.0e-15);
        approx::assert_abs_diff_eq!(g.c[1], -9.0 / 16.0, epsilon = 1.0e-15);
        approx::assert_abs_diff_eq!(2.0 * g.c[2], 12.0 * 9.0 / 32.0 + 6.0 / 16.0, epsilon = 1.0e-14);
    }
}
