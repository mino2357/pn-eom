// Gragg–Bulirsch–Stoer extrapolation method.
//
// One basic step of size H is computed several times with the explicit midpoint rule (Gragg), using
// n_1 < n_2 < ... substeps.  The result has an asymptotic expansion in even powers of the substep h = H/n, so
// polynomial extrapolation to h = 0 (Aitken–Neville) gains two orders per column:  T(k, k) has order 2k.
// The order is therefore not fixed: for a tight tolerance the method uses many columns, which is what makes it
// efficient in double-double and multiple precision.
//
// Step size and order are chosen together as in E. Hairer, S. P. Nørsett, G. Wanner, "Solving Ordinary Differential
// Equations I", 2nd ed. (1993), Sect. II.9: the column k that minimizes the work per unit step is used.
//
// Structure follows dop54.rs: `solve` attempts one step and returns the new state (or the old one after a rejection,
// with a reduced step size), `solve_to_end_time` repeats until the end time is hit exactly.
use crate::num_core::real::Real;
use crate::SmpVector;

pub struct GBS<T = f64> {
    // deltaT (size of the next basic step)
    dt: T,
    dt_max: f64,
    // tolerances: |error_i| <= abs_tol + rel_tol * max(|y_i|, |y_new_i|) in the root-mean-square sense
    abs_tol: f64,
    rel_tol: f64,
    // number of midpoint substeps for column j: 2, 4, 6, ...
    n_seq: Vec<usize>,
    // cumulative number of right-hand side evaluations for column j
    work: Vec<f64>,
    // largest column allowed, target column of the next step
    k_max: usize,
    k_target: usize,
    // the previous step was rejected (no order increase directly after)
    rejected_last: bool,
    // for debug
    num_dt_switch: i64,
    num_steps: i64,
    num_func: i64,
    last_k: usize,
    last_err: f64,
}

impl<T: Real> GBS<T> {
    // k_max = 0 selects a default that suits the precision of T
    pub fn new(dt1: T, dt_max1: f64, abs_tol1: f64, rel_tol1: f64, k_max1: usize) -> GBS<T> {
        let k_max = if k_max1 >= 3 {
            k_max1
        } else {
            // about one column per 2.5 decimal digits of the tolerance, at least 6
            let digits = -(rel_tol1.max(abs_tol1).max(T::epsilon())).log10();
            ((digits / 2.5).ceil() as usize + 2).clamp(6, 40)
        };
        let n_seq: Vec<usize> = (0..=k_max).map(|j| 2 * (j + 1)).collect();
        let mut work = vec![0.0; k_max + 1];
        // one evaluation at the start of the step is shared by all columns
        work[0] = n_seq[0] as f64 + 1.0;
        for j in 1..=k_max {
            work[j] = work[j - 1] + n_seq[j] as f64;
        }
        GBS {
            dt: dt1,
            dt_max: dt_max1,
            abs_tol: abs_tol1,
            rel_tol: rel_tol1,
            n_seq,
            work,
            k_max,
            k_target: (k_max / 2).max(2),
            rejected_last: false,
            num_dt_switch: 0,
            num_steps: 0,
            num_func: 0,
            last_k: 0,
            last_err: 0.0,
        }
    }

    // Gragg's explicit midpoint rule over one basic step with n substeps (n even), without the smoothing step
    #[inline(always)]
    fn midpoint(
        &mut self,
        func: &impl Fn(&SmpVector<T>) -> SmpVector<T>,
        x: &SmpVector<T>,
        f0: &SmpVector<T>,
        n: usize,
    ) -> SmpVector<T> {
        let dim = x.vec.len();
        let h = self.dt.clone() / T::int(n as i64);
        let h2 = h.clone() + h.clone();
        let mut z0 = x.clone();
        let mut z1 = SmpVector {
            time: x.time.clone() + h.clone(),
            vec: (0..dim)
                .map(|i| x.vec[i].clone() + h.clone() * f0.vec[i].clone())
                .collect(),
        };
        for _m in 1..n {
            let f = func(&z1);
            for i in 0..dim {
                z0.vec[i] = z0.vec[i].clone() + h2.clone() * f.vec[i].clone();
            }
            z0.time = z1.time.clone() + h.clone();
            std::mem::swap(&mut z0, &mut z1);
        }
        self.num_func += n as i64 - 1;
        z1
    }

    // scaled root-mean-square norm of a - b
    #[inline(always)]
    fn error_norm(&self, a: &SmpVector<T>, b: &SmpVector<T>, x: &SmpVector<T>) -> f64 {
        let dim = x.vec.len();
        let mut s = 0.0;
        for i in 0..dim {
            let sc = self.abs_tol + self.rel_tol * x.vec[i].to_f64().abs().max(a.vec[i].to_f64().abs());
            let d = (a.vec[i].clone() - b.vec[i].clone()).to_f64() / sc;
            s += d * d;
        }
        (s / dim as f64).sqrt()
    }

    // One step attempt.  Accepted: returns the state at x.time + dt.  Rejected: returns x and reduces dt.
    #[allow(dead_code)]
    pub fn solve(&mut self, func: impl Fn(&SmpVector<T>) -> SmpVector<T>, x: &SmpVector<T>) -> SmpVector<T> {
        let dim = x.vec.len();
        let k = self.k_target; // target column (0-based: column j has order 2 (j + 1))
        let f0 = func(x);
        self.num_func += 1;
        self.num_steps += 1;
        let h_now = self.dt.to_f64();

        // rows of the extrapolation tableau: row[l] = T(j, l)
        let mut row: Vec<SmpVector<T>> = Vec::with_capacity(k + 2);
        let mut h_opt = vec![0.0f64; self.k_max + 1];
        let mut w = vec![f64::INFINITY; self.k_max + 1];
        let mut accepted: Option<usize> = None;
        let mut err = f64::INFINITY;
        let j_last = (k + 1).min(self.k_max);

        for j in 0..=j_last {
            let n = self.n_seq[j];
            let t = self.midpoint(&func, x, &f0, n);
            // Aitken–Neville: T(j, l) = T(j, l-1) + (T(j, l-1) - T(j-1, l-1)) / ((n_j / n_{j-l})^2 - 1)
            let mut new_row: Vec<SmpVector<T>> = Vec::with_capacity(j + 1);
            new_row.push(t);
            for l in 1..=j {
                // 1 / ((n_j / n_{j-l})^2 - 1) as an exact ratio of integers (a double-precision weight would limit
                // the result to double precision)
                let (nj, nl) = (self.n_seq[j] as i64, self.n_seq[j - l] as i64);
                let den = T::ratio(nl * nl, nj * nj - nl * nl);
                let v: Vec<T> = (0..dim)
                    .map(|i| {
                        let a = new_row[l - 1].vec[i].clone();
                        a.clone() + (a - row[l - 1].vec[i].clone()) * den.clone()
                    })
                    .collect();
                new_row.push(SmpVector {
                    time: x.time.clone() + self.dt.clone(),
                    vec: v,
                });
            }
            row = new_row;
            if j == 0 {
                continue;
            }
            // error estimate of T(j, j-1) (order 2j), used for T(j, j)
            err = self.error_norm(&row[j], &row[j - 1], x);
            if !err.is_finite() {
                break;
            }
            let expo = 1.0 / (2 * j + 1) as f64;
            let fac_min = 0.02f64.powf(expo);
            let fac = (0.94 * (0.65 / err.max(1.0e-300)).powf(expo)).clamp(fac_min / 4.0, 1.0 / fac_min);
            h_opt[j] = h_now * fac;
            w[j] = self.work[j] / h_opt[j];

            // convergence is tested in the columns k-1, k, k+1 only
            if j + 1 >= k && err <= 1.0 {
                accepted = Some(j);
                break;
            }
            // column k did not converge and column k+1 cannot be expected to: give up early.
            // (The error ratio of consecutive columns is at best about (n_1 / n_{k+1})^2.)
            if j == k {
                let r = self.n_seq[(k + 1).min(self.k_max)] as f64 / self.n_seq[0] as f64;
                if err > r * r {
                    break;
                }
            }
        }
        self.last_err = err;

        match accepted {
            Some(j) => {
                // order for the next step: the column with the least work per unit step
                let mut k_new = j;
                let mut h_new = h_opt[j];
                if j >= 2 && w[j - 1] < 0.9 * w[j] {
                    k_new = j - 1;
                    h_new = h_opt[j - 1];
                } else if (j < 2 || w[j] < 0.9 * w[j - 1]) && j + 1 < self.k_max && !self.rejected_last {
                    // this column was cheap: try the next one, with the step size scaled by the extra work
                    k_new = j + 1;
                    h_new = h_opt[j] * self.work[j + 1] / self.work[j];
                }
                self.k_target = k_new.clamp(2, self.k_max - 1);
                self.dt = T::from_f64(h_new.min(self.dt_max));
                self.rejected_last = false;
                self.last_k = j;
                row.swap_remove(j)
            }
            None => {
                // rejected
                // keep the target column; step size from the error estimate of the last row computed
                let j_done = row.len() - 1;
                let k_new = k;
                if !err.is_finite() || j_done == 0 {
                    self.dt = T::from_f64(h_now * 0.25);
                } else {
                    self.dt = T::from_f64(h_opt[j_done].min(h_now * 0.9));
                }
                self.k_target = k_new.clamp(2, self.k_max - 1);
                self.rejected_last = true;
                self.num_dt_switch += 1;
                x.clone()
            }
        }
    }

    #[allow(dead_code)]
    pub fn get_num_of_dt_switch(&self) -> i64 {
        self.num_dt_switch
    }

    #[allow(dead_code)]
    pub fn get_num_of_steps(&self) -> i64 {
        self.num_steps
    }

    // number of right-hand side evaluations so far
    #[allow(dead_code)]
    pub fn get_num_of_func(&self) -> i64 {
        self.num_func
    }

    // column accepted in the last step (order 2 (k + 1))
    #[allow(dead_code)]
    pub fn get_last_column(&self) -> usize {
        self.last_k
    }

    #[allow(dead_code)]
    pub fn get_last_error(&self) -> f64 {
        self.last_err
    }

    pub fn set_delta_t(&mut self, dt: T) {
        self.dt = dt;
    }

    #[allow(dead_code)]
    pub fn get_delta_t(&self) -> T {
        self.dt.clone()
    }
}

#[cfg(test)]
pub mod gbs_tests {
    use crate::num_core::dd::DD;
    use crate::num_core::erk::{ERK, ERK_NAMES};
    use crate::num_core::gbs::GBS;
    use crate::num_core::solver::Solver;
    use crate::num_core::real::{Field, Real};
    use crate::num_core::smp_vector::SmpVector;

    // y' = y
    fn func1<T: Real>(x: &SmpVector<T>) -> SmpVector<T> {
        x.clone()
    }

    // harmonic oscillator q' = p, p' = -q
    fn oscillator<T: Real>(x: &SmpVector<T>) -> SmpVector<T> {
        SmpVector {
            time: x.time.clone(),
            vec: vec![x.vec[1].clone(), -x.vec[0].clone()],
        }
    }

    // Kepler problem, eccentricity 0.9: q'' = -q/|q|^3
    fn kepler<T: Real>(x: &SmpVector<T>) -> SmpVector<T> {
        let r2 = x.vec[0].clone() * x.vec[0].clone() + x.vec[1].clone() * x.vec[1].clone();
        let r3 = r2.clone() * r2.sqrt();
        SmpVector {
            time: x.time.clone(),
            vec: vec![
                x.vec[2].clone(),
                x.vec[3].clone(),
                -x.vec[0].clone() / r3.clone(),
                -x.vec[1].clone() / r3,
            ],
        }
    }

    #[test]
    fn napier_f64() {
        let mut sol: Solver<f64> = Solver::Gbs(GBS::new(0.1, 1.0, 1.0e-14, 1.0e-14, 0));
        let y = sol.solve_to_end_time_with(1.0, func1, &SmpVector::set_one_fill(3), |_, _| {});
        approx::assert_abs_diff_eq!(y.time, 1.0, epsilon = 0.0);
        approx::assert_abs_diff_eq!(y.vec[2], std::f64::consts::E, epsilon = 2.0e-14);
    }

    #[test]
    fn napier_dd() {
        // e to 28 digits in double-double
        let mut sol: Solver<DD> = Solver::Gbs(GBS::new(DD::from_f64(0.1), 1.0, 1.0e-27, 1.0e-27, 0));
        let y = sol.solve_to_end_time_with(DD::from_f64(1.0), func1, &SmpVector::set_one_fill(1), |_, _| {});
        let e = DD::from_f64(1.0).exp();
        assert!((y.vec[0] - e).to_f64().abs() < 1.0e-25, "error {:e}", (y.vec[0] - e).to_f64());
    }

    #[test]
    fn oscillator_dd_many_periods() {
        // 10 periods; exact solution cos t, -sin t; t_end = 20 pi rounded to DD
        let t_end = DD::PI * DD::from_f64(20.0);
        let mut sol: Solver<DD> = Solver::Gbs(GBS::new(DD::from_f64(0.1), 10.0, 1.0e-27, 1.0e-27, 0));
        let x0 = SmpVector::from_parts(DD::from_f64(0.0), vec![DD::from_f64(1.0), DD::from_f64(0.0)]);
        let y = sol.solve_to_end_time_with(t_end, oscillator, &x0, |_, _| {});
        assert!((y.vec[0] - DD::from_f64(1.0)).to_f64().abs() < 1.0e-24);
        assert!(y.vec[1].to_f64().abs() < 1.0e-24);
    }

    #[test]
    fn kepler_orders_of_convergence() {
        // one period (2 pi) of an e = 0.9 orbit starting at pericentre: the state returns to the initial one.
        // The error must follow the tolerance over many orders of magnitude.
        let e = 0.9f64;
        for (tol, bound) in [(1.0e-10, 1.0e-6), (1.0e-18, 1.0e-14), (1.0e-26, 1.0e-22)] {
            let x0 = SmpVector::from_parts(
                DD::from_f64(0.0),
                vec![
                    DD::from_f64(1.0) - DD::ratio(9, 10),
                    DD::from_f64(0.0),
                    DD::from_f64(0.0),
                    (DD::ratio(19, 10) / DD::ratio(1, 10)).sqrt(),
                ],
            );
            let mut sol: Solver<DD> = Solver::Gbs(GBS::new(DD::from_f64(1.0e-3), 10.0, tol, tol, 0));
            let y = sol.solve_to_end_time_with(DD::PI * DD::from_f64(2.0), kepler, &x0, |_, _| {});
            let mut err: f64 = 0.0;
            for i in 0..4 {
                err = err.max((y.vec[i] - x0.vec[i]).to_f64().abs());
            }
            assert!(err < bound, "tol {:e}: error {:e} (e = {})", tol, err, e);
            assert!(sol.get_num_of_func() < 200_000);
        }
    }

    // Every Runge-Kutta table: measured order of convergence with fixed steps on the Kepler problem (e = 0.5,
    // a quarter period), in double-double.  Halving the step must reduce the error by 2^order.
    #[test]
    fn erk_measured_orders() {
        for name in ERK_NAMES {
            let x0 = SmpVector::from_parts(
                DD::from_f64(0.0),
                vec![DD::ratio(1, 2), DD::from_f64(0.0), DD::from_f64(0.0), DD::from_f64(3.0).sqrt()],
            );
            let run = |n: usize| -> SmpVector<DD> {
                let h = DD::PI / DD::int(2 * n as i64);
                let mut x = x0.clone();
                for _ in 0..n {
                    // tolerance 1e300: every step is accepted, the step size is reset each time
                    let mut s: ERK<DD> = ERK::new(name, h, 1.0e9, 1.0e300, 1.0e300);
                    x = s.solve(kepler, &x);
                }
                x
            };
            let order = ERK::<DD>::new(name, DD::one(), 1.0, 1.0, 1.0).get_order();
            // reference: GBS at 1e-27
            let mut g: Solver<DD> = Solver::Gbs(GBS::new(DD::from_f64(1.0e-2), 1.0, 1.0e-27, 1.0e-27, 0));
            let r = g.solve_to_end_time_with(DD::PI / DD::int(2), kepler, &x0, |_, _| {});
            let err = |y: &SmpVector<DD>| (0..4).map(|i| (y.vec[i] - r.vec[i]).to_f64().abs()).fold(0.0, f64::max);
            let (n1, n2) = if order >= 12 { (16, 32) } else if order >= 10 { (10, 20) } else { (16, 32) };
            let (e1, e2) = (err(&run(n1)), err(&run(n2)));
            let measured = (e1 / e2).log2();
            assert!(
                measured > order as f64 - 0.7 && measured < order as f64 + 3.0,
                "{}: errors {:e} {:e}, measured order {:.2}, nominal {}",
                name, e1, e2, measured, order
            );
        }
    }

    // adaptive runs: the exact-coefficient table follows the tolerance down to double-double accuracy
    #[test]
    fn erk_adaptive_kepler() {
        for (name, tol, bound) in [("rkf78", 1.0e-24, 1.0e-19), ("dp87", 1.0e-13, 1.0e-9), ("verner98", 1.0e-13, 1.0e-9), ("feagin1210", 1.0e-13, 1.0e-9), ("feagin1412", 1.0e-13, 1.0e-9), ("feagin108", 1.0e-13, 1.0e-8)] {
            let x0 = SmpVector::from_parts(
                DD::from_f64(0.0),
                vec![DD::ratio(1, 10), DD::from_f64(0.0), DD::from_f64(0.0), DD::int(19).sqrt()],
            );
            let mut sol: Solver<DD> = Solver::new(name, DD::from_f64(1.0e-4), 10.0, tol, tol);
            let y = sol.solve_to_end_time_with(DD::PI * DD::from_f64(2.0), kepler, &x0, |_, _| {});
            let err = (0..4).map(|i| (y.vec[i] - x0.vec[i]).to_f64().abs()).fold(0.0, f64::max);
            assert!(err < bound, "{} tol {:e}: error {:e}", name, tol, err);
        }
    }
}
