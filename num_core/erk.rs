// Embedded explicit Runge–Kutta methods driven by a coefficient table.
//
//   k_i = f(y + h sum_{j<i} a_ij k_j),   y1 = y + h sum_i b_i k_i,   error estimate = h sum_i e_i k_i
//
// The tables (num_core/tableaus/*.txt, 50 digits) are produced by tools/rk_tableaus.py from DiffEqDevTools.jl:
//
//   rkf78       Fehlberg 7(8), 13 stages         exact rational coefficients
//   dp87        Dormand–Prince 8(7), 13 stages   published rationals, consistent to 2e-18
//   verner98    Verner "efficient" 9(8), 16      consistent to 2e-16
//   feagin108   Feagin 10(8), 17 stages          consistent to 3e-18
//   feagin1210  Feagin 12(10), 25 stages         consistent to 5e-17
//   feagin1412  Feagin 14(12), 35 stages         consistent to 1e-16
//
// "Consistent to" is the residual of the row-sum and quadrature order conditions of the published numbers (line
// `consistency` of the table).  Only rkf78 can be used below about 1e-17 per step; the others are double-precision
// tables whatever the number type.  Feagin's methods have no embedded formula: the estimate is h const (k_2 - k_{s-1}).
//
// Structure follows dop54.rs: `solve` attempts one step and returns the new state, or the old one (with a reduced
// step size) after a rejection.
use crate::num_core::real::Real;
use crate::SmpVector;

pub const ERK_NAMES: [&str; 6] = ["rkf78", "dp87", "verner98", "feagin108", "feagin1210", "feagin1412"];

fn table_text(name: &str) -> Option<&'static str> {
    Some(match name {
        "rkf78" => include_str!("tableaus/rkf78.txt"),
        "dp87" => include_str!("tableaus/dp87.txt"),
        "verner98" => include_str!("tableaus/verner98.txt"),
        "feagin108" => include_str!("tableaus/feagin108.txt"),
        "feagin1210" => include_str!("tableaus/feagin1210.txt"),
        "feagin1412" => include_str!("tableaus/feagin1412.txt"),
        _ => return None,
    })
}

pub struct ERK<T = f64> {
    // deltaT
    dt: T,
    dt_max: f64,
    abs_tol: f64,
    rel_tol: f64,
    // Butcher tableau: nodes, nonzero (j, a_ij) of each row, weights, error weights
    c: Vec<T>,
    a: Vec<Vec<(usize, T)>>,
    b: Vec<(usize, T)>,
    e: Vec<(usize, T)>,
    stages: usize,
    // orders of the solution and of the error estimator
    order: usize,
    embedded: usize,
    // residual of the order conditions of the table
    consistency: f64,
    // for debug
    num_dt_switch: i64,
    num_steps: i64,
    num_func: i64,
    last_err: f64,
}

impl<T: Real> ERK<T> {
    pub fn new(name: &str, dt1: T, dt_max1: f64, abs_tol1: f64, rel_tol1: f64) -> ERK<T> {
        let text = table_text(name).unwrap_or_else(|| panic!("unknown Runge-Kutta table: {}", name));
        let (mut order, mut embedded, mut stages, mut consistency) = (0, 0, 0, 0.0);
        let mut c: Vec<T> = Vec::new();
        let mut a: Vec<Vec<(usize, T)>> = Vec::new();
        let mut b: Vec<(usize, T)> = Vec::new();
        let mut e: Vec<(usize, T)> = Vec::new();
        for line in text.lines() {
            let w: Vec<&str> = line.split_whitespace().collect();
            if w.is_empty() || w[0].starts_with('#') {
                continue;
            }
            match w[0] {
                "order" => order = w[1].parse().unwrap(),
                "embedded" => embedded = w[1].parse().unwrap(),
                "consistency" => consistency = w[1].parse().unwrap(),
                "stages" => {
                    stages = w[1].parse().unwrap();
                    c = vec![T::zero(); stages];
                    a = vec![Vec::new(); stages];
                }
                "c" => c[w[1].parse::<usize>().unwrap()] = T::parse_decimal(w[2]),
                "a" => a[w[1].parse::<usize>().unwrap()].push((w[2].parse().unwrap(), T::parse_decimal(w[3]))),
                "b" => b.push((w[1].parse().unwrap(), T::parse_decimal(w[2]))),
                "e" => e.push((w[1].parse().unwrap(), T::parse_decimal(w[2]))),
                _ => panic!("bad line in table {}: {}", name, line),
            }
        }
        ERK {
            dt: dt1,
            dt_max: dt_max1,
            abs_tol: abs_tol1,
            rel_tol: rel_tol1,
            c,
            a,
            b,
            e,
            stages,
            order,
            embedded,
            consistency,
            num_dt_switch: 0,
            num_steps: 0,
            num_func: 0,
            last_err: 0.0,
        }
    }

    // One step attempt.  Accepted: returns the state at x.time + dt.  Rejected: returns x and reduces dt.
    #[allow(dead_code)]
    pub fn solve(&mut self, func: impl Fn(&SmpVector<T>) -> SmpVector<T>, x: &SmpVector<T>) -> SmpVector<T> {
        let dim = x.vec.len();
        let mut k: Vec<SmpVector<T>> = Vec::with_capacity(self.stages);
        for i in 0..self.stages {
            let mut s = vec![T::zero(); dim];
            for (j, aij) in &self.a[i] {
                for d in 0..dim {
                    s[d] = s[d].clone() + aij.clone() * k[*j].vec[d].clone();
                }
            }
            let xi = SmpVector {
                time: x.time.clone() + self.c[i].clone() * self.dt.clone(),
                vec: (0..dim).map(|d| x.vec[d].clone() + self.dt.clone() * s[d].clone()).collect(),
            };
            k.push(func(&xi));
        }
        self.num_func += self.stages as i64;
        self.num_steps += 1;
        // solution and error estimate
        let mut y = vec![T::zero(); dim];
        for (i, bi) in &self.b {
            for d in 0..dim {
                y[d] = y[d].clone() + bi.clone() * k[*i].vec[d].clone();
            }
        }
        let mut er = vec![T::zero(); dim];
        for (i, ei) in &self.e {
            for d in 0..dim {
                er[d] = er[d].clone() + ei.clone() * k[*i].vec[d].clone();
            }
        }
        let h = self.dt.to_f64();
        let mut sum = 0.0;
        for d in 0..dim {
            y[d] = x.vec[d].clone() + self.dt.clone() * y[d].clone();
            let sc = self.abs_tol + self.rel_tol * x.vec[d].to_f64().abs().max(y[d].to_f64().abs());
            let q = h * er[d].to_f64() / sc;
            sum += q * q;
        }
        let err = (sum / dim as f64).sqrt();
        self.last_err = err;
        // step size from the order of the error estimator
        let expo = 1.0 / (self.embedded as f64 + 1.0);
        let fac = if err.is_finite() {
            (0.9 * (1.0 / err.max(1.0e-300)).powf(expo)).clamp(0.2, 5.0)
        } else {
            0.2
        };
        if err.is_finite() && err <= 1.0 {
            self.dt = T::from_f64((h * fac).min(self.dt_max));
            SmpVector {
                time: x.time.clone() + T::from_f64(h),
                vec: y,
            }
        } else {
            self.dt = T::from_f64(h * fac.min(0.9));
            self.num_dt_switch += 1;
            x.clone()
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

    #[allow(dead_code)]
    pub fn get_num_of_func(&self) -> i64 {
        self.num_func
    }

    #[allow(dead_code)]
    pub fn get_order(&self) -> usize {
        self.order
    }

    #[allow(dead_code)]
    pub fn get_consistency(&self) -> f64 {
        self.consistency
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
