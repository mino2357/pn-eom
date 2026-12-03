// Common interface of the adaptive one-step solvers (DOP54, ERK, GBS) and the loop that integrates to a given time.
use crate::num_core::dop54::DOP54;
use crate::num_core::erk::{ERK, ERK_NAMES};
use crate::num_core::gbs::GBS;
use crate::num_core::real::Real;
use crate::SmpVector;

pub enum Solver<T: Real> {
    Dop54(DOP54<T>),
    Erk(ERK<T>),
    Gbs(GBS<T>),
}

impl<T: Real> Solver<T> {
    // name: "gbs", "dop54" or one of ERK_NAMES.
    // DOP54 keeps its original controller (absolute tolerance on the 2-norm, slow step growth).
    pub fn new(name: &str, dt: T, dt_max: f64, abs_tol: f64, rel_tol: f64) -> Solver<T> {
        if name == "gbs" {
            Solver::Gbs(GBS::new(dt, dt_max, abs_tol, rel_tol, 0))
        } else if name == "dop54" {
            Solver::Dop54(DOP54::new(dt, dt_max, abs_tol.max(rel_tol), 1.05, 0.9))
        } else if ERK_NAMES.contains(&name) {
            Solver::Erk(ERK::new(name, dt, dt_max, abs_tol, rel_tol))
        } else {
            panic!("unknown solver: {} (gbs, dop54, {})", name, ERK_NAMES.join(", "));
        }
    }

    // one step attempt: the new state, or x itself after a rejection
    pub fn solve(&mut self, func: impl Fn(&SmpVector<T>) -> SmpVector<T>, x: &SmpVector<T>) -> SmpVector<T> {
        match self {
            Solver::Dop54(s) => s.solve(func, x),
            Solver::Erk(s) => s.solve(func, x),
            Solver::Gbs(s) => s.solve(func, x),
        }
    }

    pub fn get_delta_t(&self) -> T {
        match self {
            Solver::Dop54(s) => s.get_delta_t(),
            Solver::Erk(s) => s.get_delta_t(),
            Solver::Gbs(s) => s.get_delta_t(),
        }
    }

    pub fn set_delta_t(&mut self, dt: T) {
        match self {
            Solver::Dop54(s) => s.set_delta_t(dt),
            Solver::Erk(s) => s.set_delta_t(dt),
            Solver::Gbs(s) => s.set_delta_t(dt),
        }
    }

    pub fn get_num_of_dt_switch(&self) -> i64 {
        match self {
            Solver::Dop54(s) => s.get_num_of_dt_switch(),
            Solver::Erk(s) => s.get_num_of_dt_switch(),
            Solver::Gbs(s) => s.get_num_of_dt_switch(),
        }
    }

    pub fn get_num_of_steps(&self) -> i64 {
        match self {
            Solver::Dop54(s) => s.get_num_of_steps(),
            Solver::Erk(s) => s.get_num_of_steps(),
            Solver::Gbs(s) => s.get_num_of_steps(),
        }
    }

    // number of right-hand side evaluations (DOP54: 7 per step attempt)
    pub fn get_num_of_func(&self) -> i64 {
        match self {
            Solver::Dop54(s) => 7 * s.get_num_of_steps(),
            Solver::Erk(s) => s.get_num_of_func(),
            Solver::Gbs(s) => s.get_num_of_func(),
        }
    }

    // Integrate to end_time, which is hit exactly (the last step is clipped; the solver's own step size is restored
    // afterwards).  `observe(old, new)` is called after every accepted step.
    pub fn solve_to_end_time_with(
        &mut self,
        end_time: T,
        func: impl Fn(&SmpVector<T>) -> SmpVector<T> + Copy,
        x: &SmpVector<T>,
        mut observe: impl FnMut(&SmpVector<T>, &SmpVector<T>),
    ) -> SmpVector<T> {
        self.solve_to_end_time_until(end_time, func, x, |a, b| {
            observe(a, b);
            false
        })
    }

    // The same, but the integration stops early (at the end of the current step) as soon as `observe` returns true.
    pub fn solve_to_end_time_until(
        &mut self,
        end_time: T,
        func: impl Fn(&SmpVector<T>) -> SmpVector<T> + Copy,
        x: &SmpVector<T>,
        mut observe: impl FnMut(&SmpVector<T>, &SmpVector<T>) -> bool,
    ) -> SmpVector<T> {
        let mut y_old = x.clone();
        let tiny = 100.0 * T::epsilon() * end_time.to_f64().abs().max(1.0);
        loop {
            let remaining = (end_time.clone() - y_old.time.clone()).to_f64();
            if remaining <= tiny {
                break;
            }
            let dt_free = self.get_delta_t();
            let clipped = dt_free.to_f64() >= remaining;
            if clipped {
                self.set_delta_t(end_time.clone() - y_old.time.clone());
            }
            let n_rej = self.get_num_of_dt_switch();
            let mut y_new = self.solve(func, &y_old);
            if self.get_num_of_dt_switch() == n_rej {
                if clipped {
                    y_new.time = end_time.clone();
                    if self.get_delta_t().to_f64() > dt_free.to_f64() || self.get_delta_t().to_f64() < remaining {
                        self.set_delta_t(dt_free);
                    }
                }
                let stop = observe(&y_old, &y_new);
                y_old = y_new;
                if stop {
                    break;
                }
            } else if self.get_delta_t().to_f64() < 1.0e-300 {
                panic!("step size underflow at t = {}", y_old.time);
            }
        }
        y_old
    }
}
