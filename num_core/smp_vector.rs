// simple vector (Vector with time).
//
// Implicit assumption: dimensions do not change.
// => No exception handling for operations with different dimensions.
//
// The element type T is any Real (f64 by default, double-double, multiple precision).
use crate::num_core::real::Real;
use std::ops;

// Simple Vector
// (time, vector)
#[derive(Clone, Debug)]
pub struct SmpVector<T = f64> {
    pub time: T,
    pub vec: Vec<T>,
}

impl<T: Real> SmpVector<T> {
    // initialize
    pub fn initialize() -> SmpVector<T> {
        todo!()
    }

    // 0 fill
    pub fn set_zero_vector(dim: usize) -> SmpVector<T> {
        SmpVector {
            time: T::zero(),
            vec: vec![T::zero(); dim],
        }
    }

    // 1 fill
    pub fn set_one_fill(dim: usize) -> SmpVector<T> {
        SmpVector {
            time: T::zero(),
            vec: vec![T::one(); dim],
        }
    }

    // Harmonic sequence vector (for testing).
    pub fn set_harmonic_vector(dim: usize) -> SmpVector<T> {
        let mut ret = SmpVector::set_zero_vector(dim);
        for i in 0..ret.vec.len() {
            ret.vec[i] = T::one() / T::from_f64(i as f64 + 1.0);
        }
        ret.time = T::zero();
        ret
    }

    // from time and components
    pub fn from_parts(time: T, vec: Vec<T>) -> SmpVector<T> {
        SmpVector { time, vec }
    }

    // 2-norm
    #[inline(always)]
    pub fn norm(self: &SmpVector<T>) -> T {
        let mut ret = T::zero();
        for i in 0..self.vec.len() {
            ret = ret + self.vec[i].clone() * self.vec[i].clone();
        }
        ret.sqrt()
    }

    // scalar product s * self (time is kept)
    #[inline(always)]
    pub fn scale(self: &SmpVector<T>, s: &T) -> SmpVector<T> {
        SmpVector {
            time: self.time.clone(),
            vec: self.vec.iter().map(|x| s.clone() * x.clone()).collect(),
        }
    }
}

// inner product
impl<T: Real> ops::Mul<&SmpVector<T>> for &SmpVector<T> {
    type Output = T;
    #[inline(always)]
    fn mul(self, rhs: &SmpVector<T>) -> Self::Output {
        let mut ret = T::zero();
        for i in 0..self.vec.len() {
            ret = ret + self.vec[i].clone() * rhs.vec[i].clone();
        }
        ret
    }
}

// sum
impl<T: Real> ops::Add for &SmpVector<T> {
    type Output = SmpVector<T>;
    #[inline(always)]
    fn add(self, right: &SmpVector<T>) -> Self::Output {
        SmpVector {
            time: self.time.clone(),
            vec: (0..self.vec.len())
                .map(|i| self.vec[i].clone() + right.vec[i].clone())
                .collect(),
        }
    }
}

// difference
impl<T: Real> ops::Sub for &SmpVector<T> {
    type Output = SmpVector<T>;
    #[inline(always)]
    fn sub(self, right: &SmpVector<T>) -> Self::Output {
        SmpVector {
            time: self.time.clone(),
            vec: (0..self.vec.len())
                .map(|i| self.vec[i].clone() - right.vec[i].clone())
                .collect(),
        }
    }
}

// scalar product
impl ops::Mul<f64> for SmpVector<f64> {
    type Output = SmpVector<f64>;
    #[inline(always)]
    fn mul(self, rhs: f64) -> Self::Output {
        let mut ret = SmpVector::set_zero_vector(self.vec.len());
        for i in 0..ret.vec.len() {
            ret.vec[i] = self.vec[i] * rhs;
        }
        ret.time = self.time;
        ret
    }
}

// scalar product
impl ops::Mul<&SmpVector<f64>> for f64 {
    type Output = SmpVector<f64>;
    #[inline(always)]
    fn mul(self, lhs: &SmpVector<f64>) -> Self::Output {
        let mut ret = SmpVector::set_zero_vector(lhs.vec.len());
        for i in 0..ret.vec.len() {
            ret.vec[i] = self * lhs.vec[i];
        }
        ret.time = lhs.time;
        ret
    }
}

//
// Unit test
//
#[cfg(test)]
pub mod tests {
    extern crate approx;
    use crate::num_core::smp_vector::SmpVector;

    #[test]
    fn vector_add() {
        let a: SmpVector = SmpVector::set_one_fill(10);
        let b: SmpVector = SmpVector::set_one_fill(10);
        let c = 2.0 * &SmpVector::set_one_fill(10);
        approx::assert_abs_diff_eq!((&a + &b).norm(), c.norm());
    }

    #[test]
    fn vector_sub() {
        let a = 2.0 * &SmpVector::set_one_fill(10);
        let b = 3.0 * &SmpVector::set_one_fill(10);
        let c = -1.0 * &SmpVector::set_one_fill(10);
        approx::assert_abs_diff_eq!((&a - &b).norm(), c.norm(), epsilon = 1.0e-14);
    }

    #[test]
    fn vector_zero() {
        let a = 2.0 * &SmpVector::set_zero_vector(10);
        approx::assert_abs_diff_eq!(a.norm(), 0.0, epsilon = 1.0e-14);
    }

    #[test]
    fn inner_product() {
        let a: SmpVector = SmpVector::set_harmonic_vector(1000);
        let b: SmpVector = SmpVector::set_harmonic_vector(1000);
        approx::assert_abs_diff_eq!((6.0 * (&a * &b)).sqrt(), 3.14, epsilon = 1.0e-2);
    }
}
