// Dormand–Prince method 4(5)
//
// Generic over the number type T (f64, double-double, multiple precision).  The Butcher coefficients are formed as
// T::ratio(p, q), i.e. rounded to the precision of T; for f64 the operations and their order are those of the original
// double-precision code.
use crate::num_core::real::Real;
use crate::SmpVector;

pub struct DOP54<T = f64> {
    // deltaT
    dt: T,
    abs_tol: f64,
    // c: Butcher tableau
    // c1: T,
    c2: T,
    c3: T,
    c4: T,
    c5: T,
    c6: T,
    c7: T,
    // A: Butcher tableau
    a21: T,
    a31: T,
    a32: T,
    a41: T,
    a42: T,
    a43: T,
    a51: T,
    a52: T,
    a53: T,
    a54: T,
    a61: T,
    a62: T,
    a63: T,
    a64: T,
    a65: T,
    a71: T,
    a72: T,
    a73: T,
    a74: T,
    a75: T,
    a76: T,
    // b1: Butcher tableau
    b11: T,
    b12: T,
    b13: T,
    b14: T,
    b15: T,
    b16: T,
    b17: T,
    // b1: Butcher tableau
    b21: T,
    b22: T,
    b23: T,
    b24: T,
    b25: T,
    b26: T,
    b27: T,
    // dt scale factor
    dt_scale_up_factor: f64,
    dt_scale_down_factor: f64,
    dt_max: f64,
    // solver order
    order: f64,
    // for debug
    num_dt_switch: i64,
    num_steps: i64,
}

impl<T: Real> DOP54<T> {
    #[allow(dead_code)]
    pub fn new(
        dt1: T,
        dt_max1: f64,
        abs_tol1: f64,
        dt_scale_up_factor1: f64,
        dt_sale_down_factor1: f64,
    ) -> DOP54<T> {
        DOP54 {
            // c: Butcher tableau
            dt: dt1,
            abs_tol: abs_tol1,
            //c1: T::int(0),
            c2: T::ratio(1, 5),
            c3: T::ratio(3, 10),
            c4: T::ratio(4, 5),
            c5: T::ratio(8, 9),
            c6: T::int(1),
            c7: T::int(1),
            // A: Butcher tableau
            a21: T::ratio(1, 5),
            a31: T::ratio(3, 40),
            a32: T::ratio(9, 40),
            a41: T::ratio(44, 45),
            a42: T::ratio(-56, 15),
            a43: T::ratio(32, 9),
            a51: T::ratio(19372, 6561),
            a52: T::ratio(-25360, 2187),
            a53: T::ratio(64448, 6561),
            a54: T::ratio(-212, 729),
            a61: T::ratio(9017, 3168),
            a62: T::ratio(-355, 33),
            a63: T::ratio(46732, 5247),
            a64: T::ratio(49, 176),
            a65: T::ratio(-5103, 18656),
            a71: T::ratio(35, 384),
            a72: T::int(0),
            a73: T::ratio(500, 1113),
            a74: T::ratio(125, 192),
            a75: T::ratio(-2187, 6784),
            a76: T::ratio(11, 84),
            // b1: Butcher tableau
            b11: T::ratio(35, 384),
            b12: T::int(0),
            b13: T::ratio(500, 1113),
            b14: T::ratio(125, 192),
            b15: T::ratio(-2187, 6784),
            b16: T::ratio(11, 84),
            b17: T::int(0),
            // b1: Butcher tableau
            b21: T::ratio(5179, 57600),
            b22: T::int(0),
            b23: T::ratio(7571, 16695),
            b24: T::ratio(393, 640),
            b25: T::ratio(-92097, 339200),
            b26: T::ratio(187, 2100),
            b27: T::ratio(1, 40),
            // dt scale factor
            dt_scale_down_factor: dt_sale_down_factor1,
            dt_scale_up_factor: dt_scale_up_factor1,
            dt_max: dt_max1,
            // solver order
            order: 5.0,
            // for debug
            num_dt_switch: 0,
            num_steps: 0,
        }
    }

    #[inline(always)]
    pub fn solve_5th_order(
        &self,
        func: impl Fn(&SmpVector<T>) -> SmpVector<T>,
        x: &SmpVector<T>,
    ) -> SmpVector<T> {
        // 1
        let k1 = func(x).scale(&self.dt);
        // 2
        let t21 = k1.scale(&self.a21);
        let mut t22 = x + &t21;
        t22.time = x.time.clone() + self.c2.clone() * self.dt.clone();
        let k2 = func(&t22).scale(&self.dt);
        // 3
        let t31 = &k1.scale(&self.a31) + &k2.scale(&self.a32);
        let mut t32 = x + &t31;
        t32.time = x.time.clone() + self.c3.clone() * self.dt.clone();
        let k3 = func(&t32).scale(&self.dt);
        // 4
        let t41 = &k1.scale(&self.a41) + &k2.scale(&self.a42);
        let t42 = &t41 + &k3.scale(&self.a43);
        let mut t45 = x + &t42;
        t45.time = x.time.clone() + self.c4.clone() * self.dt.clone();
        let k4 = func(&t45).scale(&self.dt);
        // 5
        let t51 = &k1.scale(&self.a51) + &k2.scale(&self.a52);
        let t52 = &t51 + &k3.scale(&self.a53);
        let t53 = &t52 + &k4.scale(&self.a54);
        let mut t54 = x + &t53;
        t54.time = x.time.clone() + self.c5.clone() * self.dt.clone();
        let k5 = func(&t54).scale(&self.dt);
        // 6
        let t61 = &k1.scale(&self.a61) + &k2.scale(&self.a62);
        let t62 = &t61 + &k3.scale(&self.a63);
        let t63 = &t62 + &k4.scale(&self.a64);
        let t64 = &t63 + &k5.scale(&self.a65);
        let mut t65 = x + &t64;
        t65.time = x.time.clone() + self.c6.clone() * self.dt.clone();
        let k6 = func(&t65).scale(&self.dt);
        // 7
        let t71 = &k1.scale(&self.a71) + &k2.scale(&self.a72);
        let t72 = &t71 + &k3.scale(&self.a73);
        let t73 = &t72 + &k4.scale(&self.a74);
        let t74 = &t73 + &k5.scale(&self.a75);
        let t75 = &t74 + &k6.scale(&self.a76);
        let mut t76 = x + &t75;
        t76.time = x.time.clone() + self.c7.clone() * self.dt.clone();
        let k7 = func(&t76).scale(&self.dt);
        // 5th order sol.
        let s1 = &k1.scale(&self.b11) + &k2.scale(&self.b12);
        let s2 = &s1 + &k3.scale(&self.b13);
        let s3 = &s2 + &k4.scale(&self.b14);
        let s4 = &s3 + &k5.scale(&self.b15);
        let s5 = &s4 + &k6.scale(&self.b16);
        let s6 = &s5 + &k7.scale(&self.b17);
        //
        SmpVector {
            time: self.dt.clone() + x.time.clone(),
            vec: (x + &s6).vec,
        }
    }

    #[allow(dead_code)]
    #[inline(always)]
    pub fn solve_4th_order(
        &self,
        func: impl Fn(&SmpVector<T>) -> SmpVector<T>,
        x: &SmpVector<T>,
    ) -> SmpVector<T> {
        // 1
        let k1 = func(x).scale(&self.dt);
        // 2
        let t21 = k1.scale(&self.a21);
        let mut t22 = x + &t21;
        t22.time = x.time.clone() + self.c2.clone() * self.dt.clone();
        let k2 = func(&t22).scale(&self.dt);
        // 3
        let t31 = &k1.scale(&self.a31) + &k2.scale(&self.a32);
        let mut t32 = x + &t31;
        t32.time = x.time.clone() + self.c3.clone() * self.dt.clone();
        let k3 = func(&t32).scale(&self.dt);
        // 4
        let t41 = &k1.scale(&self.a41) + &k2.scale(&self.a42);
        let t42 = &t41 + &k3.scale(&self.a43);
        let mut t43 = x + &t42;
        t43.time = x.time.clone() + self.c4.clone() * self.dt.clone();
        let k4 = func(&t43).scale(&self.dt);
        // 5
        let t51 = &k1.scale(&self.a51) + &k2.scale(&self.a52);
        let t52 = &t51 + &k3.scale(&self.a53);
        let t53 = &t52 + &k4.scale(&self.a54);
        let mut t54 = x + &t53;
        t54.time = x.time.clone() + self.c5.clone() * self.dt.clone();
        let k5 = func(&t54).scale(&self.dt);
        // 6
        let t61 = &k1.scale(&self.a61) + &k2.scale(&self.a62);
        let t62 = &t61 + &k3.scale(&self.a63);
        let t63 = &t62 + &k4.scale(&self.a64);
        let t64 = &t63 + &k5.scale(&self.a65);
        let mut t65 = x + &t64;
        t65.time = x.time.clone() + self.c6.clone() * self.dt.clone();
        let k6 = func(&t65).scale(&self.dt);
        // 7
        let t71 = &k1.scale(&self.a71) + &k2.scale(&self.a72);
        let t72 = &t71 + &k3.scale(&self.a73);
        let t73 = &t72 + &k4.scale(&self.a74);
        let t74 = &t73 + &k5.scale(&self.a75);
        let t75 = &t74 + &k6.scale(&self.a76);
        let mut t76 = x + &t75;
        t76.time = x.time.clone() + self.c7.clone() * self.dt.clone();
        let k7 = func(&t76).scale(&self.dt);
        // 5th order sol.
        let s1 = &k1.scale(&self.b21) + &k2.scale(&self.b22);
        let s2 = &s1 + &k3.scale(&self.b23);
        let s3 = &s2 + &k4.scale(&self.b24);
        let s4 = &s3 + &k5.scale(&self.b25);
        let s5 = &s4 + &k6.scale(&self.b26);
        let s6 = &s5 + &k7.scale(&self.b27);
        //
        SmpVector {
            time: self.dt.clone() + x.time.clone(),
            vec: (x + &s6).vec,
        }
    }

    #[allow(dead_code)]
    #[inline(always)]
    pub fn solve(&mut self, func: impl Fn(&SmpVector<T>) -> SmpVector<T>, x: &SmpVector<T>) -> SmpVector<T> {
        // 1
        let k1 = func(x).scale(&self.dt);
        // 2
        let t21 = k1.scale(&self.a21);
        let mut t22 = x + &t21;
        t22.time = x.time.clone() + self.c2.clone() * self.dt.clone();
        let k2 = func(&t22).scale(&self.dt);
        // 3
        let t31 = &k1.scale(&self.a31) + &k2.scale(&self.a32);
        let mut t32 = x + &t31;
        t32.time = x.time.clone() + self.c3.clone() * self.dt.clone();
        let k3 = func(&t32).scale(&self.dt);
        // 4
        let t41 = &k1.scale(&self.a41) + &k2.scale(&self.a42);
        let t42 = &t41 + &k3.scale(&self.a43);
        let mut t45 = x + &t42;
        t45.time = x.time.clone() + self.c4.clone() * self.dt.clone();
        let k4 = func(&t45).scale(&self.dt);
        // 5
        let t51 = &k1.scale(&self.a51) + &k2.scale(&self.a52);
        let t52 = &t51 + &k3.scale(&self.a53);
        let t53 = &t52 + &k4.scale(&self.a54);
        let mut t54 = x + &t53;
        t54.time = x.time.clone() + self.c5.clone() * self.dt.clone();
        let k5 = func(&t54).scale(&self.dt);
        // 6
        let t61 = &k1.scale(&self.a61) + &k2.scale(&self.a62);
        let t62 = &t61 + &k3.scale(&self.a63);
        let t63 = &t62 + &k4.scale(&self.a64);
        let t64 = &t63 + &k5.scale(&self.a65);
        let mut t65 = x + &t64;
        t65.time = x.time.clone() + self.c6.clone() * self.dt.clone();
        let k6 = func(&t65).scale(&self.dt);
        // 7
        let t71 = &k1.scale(&self.a71) + &k2.scale(&self.a72);
        let t72 = &t71 + &k3.scale(&self.a73);
        let t73 = &t72 + &k4.scale(&self.a74);
        let t74 = &t73 + &k5.scale(&self.a75);
        let t75 = &t74 + &k6.scale(&self.a76);
        let mut t76 = x + &t75;
        t76.time = x.time.clone() + self.c7.clone() * self.dt.clone();
        let k7 = func(&t76).scale(&self.dt);
        // 4th order sol.
        let s41 = &k1.scale(&self.b21) + &k2.scale(&self.b22);
        let s42 = &s41 + &k3.scale(&self.b23);
        let s43 = &s42 + &k4.scale(&self.b24);
        let s44 = &s43 + &k5.scale(&self.b25);
        let s45 = &s44 + &k6.scale(&self.b26);
        let s46 = &s45 + &k7.scale(&self.b27);
        //
        let x_order_4 = SmpVector {
            time: self.dt.clone() + x.time.clone(),
            vec: (x + &s46).vec,
        };
        // 5th order sol.
        let s51 = &k1.scale(&self.b11) + &k2.scale(&self.b12);
        let s52 = &s51 + &k3.scale(&self.b13);
        let s53 = &s52 + &k4.scale(&self.b14);
        let s54 = &s53 + &k5.scale(&self.b15);
        let s55 = &s54 + &k6.scale(&self.b16);
        let s56 = &s55 + &k7.scale(&self.b17);
        //
        let x_order_5 = SmpVector {
            time: self.dt.clone() + x.time.clone(),
            vec: (x + &s56).vec,
        };
        // adaptive dt
        let err_45 = (&x_order_5 - &x_order_4).norm().to_f64();
        //println!("{:.14}", self.num_dt_switch);
        if err_45 > self.abs_tol {
            self.dt = T::from_f64(self.dt_scale_down_factor)
                * self.dt.clone()
                * T::from_f64((self.abs_tol / err_45).powf(1.0 / self.order));
            self.num_dt_switch += 1;
            self.num_steps += 1;
            x.clone()
        } else {
            self.dt = self.dt.clone() * T::from_f64(self.dt_scale_up_factor);
            if self.dt.to_f64() > self.dt_max {
                self.dt = T::from_f64(self.dt_max);
            }
            self.num_steps += 1;
            x_order_5
        }
    }

    #[allow(dead_code)]
    #[inline(always)]
    pub fn get_num_of_dt_switch(&self) -> i64 {
        self.num_dt_switch
    }

    #[allow(dead_code)]
    #[inline(always)]
    pub fn get_num_of_steps(&self) -> i64 {
        self.num_steps
    }

    #[allow(dead_code)]
    #[inline(always)]
    pub fn solve_to_end_time(
        &mut self,
        end_time: T,
        func: impl Fn(&SmpVector<T>) -> SmpVector<T> + Copy,
        x: &SmpVector<T>,
    ) -> SmpVector<T> {
        let mut _y_new = x.clone();
        let mut y_old = x.clone();
        loop {
            _y_new = self.solve(func, &y_old);
            if _y_new.time > end_time {
                let to_end = end_time.clone() - y_old.time.clone();
                self.set_delta_t(to_end);
                _y_new = self.solve_5th_order(func, &y_old);
                println!("{:.14} {:.14}", _y_new.time, _y_new.vec[0]);
                break;
            }
            y_old = _y_new.clone();
            println!("{:.14} {:.14}", _y_new.time, _y_new.vec[0]);
        }
        _y_new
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
pub mod dop54_tests {
    use crate::num_core::dop54::DOP54;
    use crate::num_core::smp_vector::SmpVector;

    #[inline(always)]
    pub fn func1(x: &SmpVector) -> SmpVector {
        let ret = x.clone();
        ret.clone()
    }

    #[test]
    fn adaptive_time_steps1() {
        extern crate approx;

        // settings
        let init_dt = 1.0e-6;
        let dt_max = 0.2;
        let abs_tol = 1.0e-12;
        let dt_scale_up_factor = 1.005;
        let dt_scale_down_factor = 0.9;
        // ODE solver
        let mut sol = DOP54::new(
            init_dt,
            dt_max,
            abs_tol,
            dt_scale_up_factor,
            dt_scale_down_factor,
        );

        let mut y1 = SmpVector::set_one_fill(2);
        loop {
            let y2 = sol.solve(func1, &y1);
            y1 = y2;
            if y1.time > 10.0 {
                break;
            }
        }

        assert_eq!(sol.num_dt_switch, 98);
        assert_eq!(sol.num_steps, 4661);
        approx::assert_abs_diff_eq!(y1.time, 10.00061711082885, epsilon = 1.0e-14);
        approx::assert_abs_diff_eq!(y1.vec[0], 22040.062760356937, epsilon = 1.0e-14);
    }

    #[test]
    fn forth_order() {
        extern crate approx;

        // settings
        let init_dt = 1.0e-3;
        let dt_max = 0.2;
        let abs_tol = 1.0e-12;
        let dt_scale_up_factor = 1.001;
        let dt_scale_down_factor = 0.2;
        let s = DOP54::new(
            init_dt,
            dt_max,
            abs_tol,
            dt_scale_up_factor,
            dt_scale_down_factor,
        );

        let mut y1 = SmpVector::set_one_fill(1);
        for _i in 0..1000 {
            let y2 = s.solve_4th_order(func1, &y1);
            y1 = y2;
        }

        approx::assert_abs_diff_eq!(y1.vec[0], std::f64::consts::E, epsilon = 1.0e-11);
    }

    #[test]
    fn fifth_order() {
        extern crate approx;

        // settings
        let init_dt = 1.0e-3;
        let dt_max = 0.1;
        let abs_tol = 1.0e-12;
        let dt_scale_up_factor = 1.001;
        let dt_scale_down_factor = 0.2;
        let s = DOP54::new(
            init_dt,
            dt_max,
            abs_tol,
            dt_scale_up_factor,
            dt_scale_down_factor,
        );

        let mut y1 = SmpVector::set_one_fill(1);
        for _i in 0..1000 {
            let y2 = s.solve_5th_order(func1, &y1);
            y1 = y2;
        }

        approx::assert_abs_diff_eq!(y1.vec[0], std::f64::consts::E, epsilon = 1.0e-11);
    }

    #[test]
    fn calc_ode_napier() {
        // ODE solver
        let mut sol = DOP54::new(1.0e-1, 0.2, 1.0e-14, 1.003, 1.0);
        // initial vector
        let x = SmpVector::set_one_fill(100);
        let y1 = sol.solve_to_end_time(1.0, func1, &x);
        //
        approx::assert_abs_diff_eq!(y1.vec[99], std::f64::consts::E, epsilon = 1.0e-13);
    }
}
