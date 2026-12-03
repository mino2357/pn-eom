// Post-Newtonian N-body right-hand sides (N = 3 for the generated parts), generic over the number type.
//
//   Newton : written out below (any N).
//   1PN, 2PN : harmonic-gauge Fokker Lagrangian L = L0 + L2/c^2 + L4/c^4 (docs/fokker_2pn.md).  The gradients of L2 and
//              L4 are generated code (lagr_gen.rs, from sims/three_body/fokker_L.py).  The generalized Euler–Lagrange
//              expression  E = dL/dy - d/dt dL/dv + d^2/dt^2 dL/da  needs time derivatives along a curve; they are
//              taken by evaluating the gradients on truncated Taylor series (Jet).  The acceleration is then
//              order-reduced exactly as in sims/three_body/pn3.py:
//                 a0 = Newton,   m a1 = E2[y, v, a0],   m a2 = E2[.., a0 + a1] - E2[.., a0] + E4[y, v, a0, b0, c0]
//              (b0, c0: first and second time derivatives of a0 along the Newtonian flow),  a = a0 + a1/c^2 + a2/c^4.
//   3PN (two-body terms only) : the pairwise sum of the two-body 3PN acceleration of Blanchet's Living Review
//              eq. (339) (pair_gen.rs).  The 3PN terms that involve three bodies at once are NOT known in this
//              repository (docs/fokker_3pn.md, Sect. 18) and are missing.
#[rustfmt::skip]
pub mod lagr_gen;
#[rustfmt::skip]
pub mod pair_gen;

use crate::num_core::jet::Jet;
use crate::num_core::real::{Field, Real};
use crate::SmpVector;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Model {
    Newton,
    PN1,
    PN2,
    // 2PN N-body + two-body 3PN terms (incomplete 3PN: three-body 3PN terms missing)
    PN3Pair,
    // 1PN N-body + two-body 2PN terms: the same truncation as PN3Pair one order lower, where the complete answer
    // (PN2) is known.  Used to measure how much of a PN order the two-body terms capture.
    PN2Pair,
    // pairwise sums of the two-body formulas only, through 1PN / 2PN (to measure the size of the three-body terms)
    Pair1,
    Pair2,
}

impl Model {
    pub fn parse(s: &str) -> Model {
        match s {
            "N" | "newton" => Model::Newton,
            "1pn" => Model::PN1,
            "2pn" => Model::PN2,
            "3pn-pair" => Model::PN3Pair,
            "2pn-pair" => Model::PN2Pair,
            "pair1" => Model::Pair1,
            "pair2" => Model::Pair2,
            _ => panic!("unknown model {} (N, 1pn, 2pn, 3pn-pair, 2pn-pair, pair1, pair2)", s),
        }
    }
}

// Newtonian accelerations, any number of bodies: a_a = -G sum_b m_b (y_a - y_b)/r^3
pub fn newton_acc<F: Field>(m: &[F], g: &F, y: &[F]) -> Vec<F> {
    let n = m.len();
    let mut acc = vec![F::zero(); 3 * n];
    for a in 0..n {
        for b in (a + 1)..n {
            let d: [F; 3] = std::array::from_fn(|k| y[3 * a + k].clone() - y[3 * b + k].clone());
            let r2 = d[0].clone() * d[0].clone() + d[1].clone() * d[1].clone() + d[2].clone() * d[2].clone();
            let w = g.clone() / (r2.clone() * r2.sqrt());
            for k in 0..3 {
                let f = w.clone() * d[k].clone();
                acc[3 * a + k] = acc[3 * a + k].clone() - m[b].clone() * f.clone();
                acc[3 * b + k] = acc[3 * b + k].clone() + m[a].clone() * f;
            }
        }
    }
    acc
}

// Newtonian energy: sum m v^2/2 - G sum_{a<b} m_a m_b / r_ab
pub fn newton_energy<F: Field>(m: &[F], g: &F, y: &[F], v: &[F]) -> F {
    let n = m.len();
    let mut e = F::zero();
    for a in 0..n {
        let v2 = v[3 * a].clone() * v[3 * a].clone() + v[3 * a + 1].clone() * v[3 * a + 1].clone() + v[3 * a + 2].clone() * v[3 * a + 2].clone();
        e = e + (m[a].clone() * v2).mul_ratio(1, 2);
        for b in (a + 1)..n {
            let d: [F; 3] = std::array::from_fn(|k| y[3 * a + k].clone() - y[3 * b + k].clone());
            let r2 = d[0].clone() * d[0].clone() + d[1].clone() * d[1].clone() + d[2].clone() * d[2].clone();
            e = e - g.clone() * m[a].clone() * m[b].clone() / r2.sqrt();
        }
    }
    e
}

fn jets<F: Field, const K: usize>(cols: &[&[F]]) -> Vec<Jet<F, K>> {
    // cols[j][i]: j-th Taylor coefficient of component i
    (0..cols[0].len())
        .map(|i| Jet {
            c: std::array::from_fn(|j| if j < cols.len() { cols[j][i].clone() } else { F::zero() }),
        })
        .collect()
}

fn lift<F: Field, const K: usize>(x: &[F]) -> Vec<Jet<F, K>> {
    x.iter().map(|z| Jet::constant(z.clone())).collect()
}

fn half<F: Field>(x: &[F]) -> Vec<F> {
    x.iter().map(|z| z.mul_ratio(1, 2)).collect()
}

pub struct System<T> {
    pub m: Vec<T>,
    pub g: T,
    // 1/c^2
    pub eps2: T,
    pub model: Model,
    // gauge constant r'_0 of the 3PN logarithms
    pub rp0: T,
}

// the three pieces of the order-reduced acceleration and what the energy needs
pub struct Pieces<T> {
    pub a0: Vec<T>,
    pub a1: Vec<T>,
    pub a2: Vec<T>,
}

impl<T: Field> System<T> {
    pub fn new(m: Vec<T>, g: T, c: Option<T>, model: Model) -> System<T> {
        let eps2 = match c {
            Some(c) => T::one() / (c.clone() * c),
            None => T::zero(),
        };
        System {
            m,
            g,
            eps2,
            model,
            rp0: T::one(),
        }
    }

    // E2[y, v, a] = dL2/dy - d/dt dL2/dv along y(t) = y + v t + ..., v(t) = v + a t
    fn e2(&self, y: &[T], v: &[T], a: &[T]) -> Vec<T> {
        let yj: Vec<Jet<T, 2>> = jets(&[y, v]);
        let vj: Vec<Jet<T, 2>> = jets(&[v, a]);
        let (_, gy, gv) = lagr_gen::lagr2_n3(&yj, &vj, &lift(&self.m), &Jet::constant(self.g.clone()));
        (0..y.len()).map(|i| gy[i].c[0].clone() - gv[i].c[1].clone()).collect()
    }

    // a0, a1, a2 of the order-reduced acceleration (N = 3)
    pub fn pieces(&self, y: &[T], v: &[T], order: usize) -> Pieces<T> {
        assert!(self.m.len() == 3, "the generated 1PN and 2PN code is for three bodies");
        let n3 = y.len();
        let mm = |i: usize| self.m[i / 3].clone();
        let a0 = newton_acc(&self.m, &self.g, y);
        let e2_0 = self.e2(y, v, &a0);
        let a1: Vec<T> = (0..n3).map(|i| e2_0[i].clone() / mm(i)).collect();
        if order < 2 {
            return Pieces { a0, a1, a2: vec![T::zero(); n3] };
        }
        // b0 = d a0/dt, c0 = d^2 a0/dt^2 along the Newtonian flow: a0 evaluated on y + v t + a0 t^2/2
        let a0h = half(&a0);
        let yj: Vec<Jet<T, 3>> = jets(&[y, v, &a0h]);
        let aj = newton_acc(&lift(&self.m), &Jet::constant(self.g.clone()), &yj);
        let b0: Vec<T> = aj.iter().map(|z| z.c[1].clone()).collect();
        let c0h: Vec<T> = aj.iter().map(|z| z.c[2].clone()).collect(); // c0 / 2
        // response of E2 to the change a0 -> a0 + a1 (E2 is linear in the acceleration)
        let a01: Vec<T> = (0..n3).map(|i| a0[i].clone() + a1[i].clone()).collect();
        let e2_1 = self.e2(y, v, &a01);
        // E4 = dL4/dy - d/dt dL4/dv + d^2/dt^2 dL4/da on y + v t + a0 t^2/2, v + a0 t + b0 t^2/2, a0 + b0 t + c0 t^2/2
        let b0h = half(&b0);
        let vj: Vec<Jet<T, 3>> = jets(&[v, &a0, &b0h]);
        let acj: Vec<Jet<T, 3>> = jets(&[&a0, &b0, &c0h]);
        let (_, gy, gv, ga) = lagr_gen::lagr4_n3(&yj, &vj, &acj, &lift(&self.m), &Jet::constant(self.g.clone()));
        let a2: Vec<T> = (0..n3)
            .map(|i| {
                let e4 = gy[i].c[0].clone() - gv[i].c[1].clone() + ga[i].c[2].clone() + ga[i].c[2].clone();
                (e2_1[i].clone() - e2_0[i].clone() + e4) / mm(i)
            })
            .collect();
        Pieces { a0, a1, a2 }
    }

    // pairwise sums of the two-body k-PN terms of eq. (339): accelerations and energy
    pub fn pair_sum(&self, k: usize, y: &[T], v: &[T]) -> (Vec<T>, T) {
        let n = self.m.len();
        let mut acc = vec![T::zero(); 3 * n];
        let mut en = T::zero();
        for a in 0..n {
            for b in 0..n {
                if a == b {
                    continue;
                }
                let (ya, yb, va, vb) = (&y[3 * a..3 * a + 3], &y[3 * b..3 * b + 3], &v[3 * a..3 * a + 3], &v[3 * b..3 * b + 3]);
                let (f, e) = match k {
                    1 => pair_gen::pair1(ya, yb, va, vb, &self.m[a], &self.m[b], &self.g, &self.rp0),
                    2 => pair_gen::pair2(ya, yb, va, vb, &self.m[a], &self.m[b], &self.g, &self.rp0),
                    3 => pair_gen::pair3(ya, yb, va, vb, &self.m[a], &self.m[b], &self.g, &self.rp0),
                    _ => panic!("pair terms exist for 1PN, 2PN, 3PN"),
                };
                for i in 0..3 {
                    acc[3 * a + i] = acc[3 * a + i].clone() + f[i].clone();
                }
                en = en + e;
            }
        }
        // each half-energy contains the one-body kinetic term of body a (3/8, 5/16, 35/128 m v^(2k+2)); summed over
        // the n - 1 partners it is counted n - 1 times instead of once
        let (p, q) = [(3, 8), (5, 16), (35, 128)][k - 1];
        for a in 0..n {
            let v2 = v[3 * a].clone() * v[3 * a].clone() + v[3 * a + 1].clone() * v[3 * a + 1].clone() + v[3 * a + 2].clone() * v[3 * a + 2].clone();
            let mut w = v2.clone();
            for _ in 0..k {
                w = w * v2.clone();
            }
            en = en - (self.m[a].clone() * w).mul_ratio(p * (n as i64 - 2), q);
        }
        (acc, en)
    }

    // acceleration of the chosen model
    pub fn acc(&self, y: &[T], v: &[T]) -> Vec<T> {
        let e2 = self.eps2.clone();
        let e4 = e2.clone() * e2.clone();
        match self.model {
            Model::Newton => newton_acc(&self.m, &self.g, y),
            Model::PN1 | Model::PN2 | Model::PN3Pair | Model::PN2Pair => {
                let order = if self.model == Model::PN1 || self.model == Model::PN2Pair { 1 } else { 2 };
                let p = self.pieces(y, v, order);
                let mut a: Vec<T> = (0..y.len())
                    .map(|i| p.a0[i].clone() + e2.clone() * p.a1[i].clone() + e4.clone() * p.a2[i].clone())
                    .collect();
                if self.model == Model::PN3Pair {
                    let e6 = e4 * e2;
                    let (a3, _) = self.pair_sum(3, y, v);
                    for i in 0..a.len() {
                        a[i] = a[i].clone() + e6.clone() * a3[i].clone();
                    }
                } else if self.model == Model::PN2Pair {
                    let (a2, _) = self.pair_sum(2, y, v);
                    for i in 0..a.len() {
                        a[i] = a[i].clone() + e4.clone() * a2[i].clone();
                    }
                }
                a
            }
            Model::Pair1 | Model::Pair2 => {
                let mut a = newton_acc(&self.m, &self.g, y);
                let (a1, _) = self.pair_sum(1, y, v);
                for i in 0..a.len() {
                    a[i] = a[i].clone() + e2.clone() * a1[i].clone();
                }
                if self.model == Model::Pair2 {
                    let (a2, _) = self.pair_sum(2, y, v);
                    for i in 0..a.len() {
                        a[i] = a[i].clone() + e4.clone() * a2[i].clone();
                    }
                }
                a
            }
        }
    }

    // Conserved energy of the model (conserved up to the next PN order).
    //   E = v.(dL/dv - d/dt dL/da) + a.dL/da - L  for the Lagrangian parts; the pair models and the 3PN two-body
    //   terms use the two-body energy of eq. (340).
    pub fn energy(&self, y: &[T], v: &[T]) -> T {
        let e2 = self.eps2.clone();
        let e4 = e2.clone() * e2.clone();
        let mut en = newton_energy(&self.m, &self.g, y, v);
        match self.model {
            Model::Newton => {}
            Model::Pair1 | Model::Pair2 => {
                en = en + e2 * self.pair_sum(1, y, v).1;
                if self.model == Model::Pair2 {
                    en = en + e4 * self.pair_sum(2, y, v).1;
                }
            }
            Model::PN1 | Model::PN2 | Model::PN3Pair | Model::PN2Pair => {
                let n3 = y.len();
                let (l2, _, gv2) = lagr_gen::lagr2_n3(y, v, &self.m, &self.g);
                let mut s = -l2;
                for i in 0..n3 {
                    s = s + v[i].clone() * gv2[i].clone();
                }
                en = en + e2.clone() * s;
                if self.model == Model::PN2Pair {
                    en = en + e4.clone() * self.pair_sum(2, y, v).1;
                } else if self.model != Model::PN1 {
                    let a0 = newton_acc(&self.m, &self.g, y);
                    let yj: Vec<Jet<T, 2>> = jets(&[y, v]);
                    let b0: Vec<T> = newton_acc(&lift(&self.m), &Jet::constant(self.g.clone()), &yj).iter().map(|z| z.c[1].clone()).collect();
                    let vj: Vec<Jet<T, 2>> = jets(&[v, &a0]);
                    let aj: Vec<Jet<T, 2>> = jets(&[&a0, &b0]);
                    let (l4, _, gv4, ga4) = lagr_gen::lagr4_n3(&yj, &vj, &aj, &lift(&self.m), &Jet::constant(self.g.clone()));
                    let mut s = -l4.c[0].clone();
                    for i in 0..n3 {
                        s = s + v[i].clone() * (gv4[i].c[0].clone() - ga4[i].c[1].clone()) + a0[i].clone() * ga4[i].c[0].clone();
                    }
                    en = en + e4.clone() * s;
                }
                if self.model == Model::PN3Pair {
                    en = en + e4 * e2 * self.pair_sum(3, y, v).1;
                }
            }
        }
        en
    }
}

impl<T: Real> System<T> {
    // right-hand side for the solvers: state (y, v) -> (v, a)
    pub fn rhs(&self, x: &SmpVector<T>) -> SmpVector<T> {
        let n3 = x.vec.len() / 2;
        let (y, v) = x.vec.split_at(n3);
        let a = self.acc(y, v);
        let mut out = Vec::with_capacity(2 * n3);
        out.extend_from_slice(v);
        out.extend(a);
        SmpVector {
            time: x.time.clone(),
            vec: out,
        }
    }
}

#[cfg(test)]
pub mod tests {
    use super::{Model, System};
    use crate::num_core::dd::DD;
    use crate::num_core::real::{Field, Real};

    struct Point {
        kind: String,
        f: std::collections::HashMap<String, Vec<f64>>,
    }

    fn reference() -> Vec<Point> {
        let mut pts: Vec<Point> = Vec::new();
        for line in include_str!("testdata/pn3_reference.txt").lines() {
            let w: Vec<&str> = line.split_whitespace().collect();
            if w.is_empty() {
                continue;
            }
            if w[0].starts_with("point") {
                pts.push(Point { kind: w[0].to_string(), f: Default::default() });
            } else {
                pts.last_mut().unwrap().f.insert(w[0].to_string(), w[1..].iter().map(|s| s.parse().unwrap()).collect());
            }
        }
        pts
    }

    fn rel_err(a: &[f64], b: &[f64]) -> f64 {
        let scale = b.iter().fold(0.0f64, |s, x| s.max(x.abs()));
        a.iter().zip(b).fold(0.0f64, |s, (x, y)| s.max((x - y).abs())) / scale
    }

    fn sys<T: Real>(m: &[f64], model: Model) -> System<T> {
        System::new(m.iter().map(|x| T::from_f64(*x)).collect(), T::one(), Some(T::one()), model)
    }

    // Three bodies: Newton, 1PN and 2PN pieces of the acceleration and the energy against sims/three_body/pn3.py
    // (JAX automatic differentiation of the same Lagrangian; an independent way of taking the derivatives).
    #[test]
    fn three_body_against_pn3_py() {
        let mut n = 0;
        for p in reference().iter().filter(|p| p.kind == "point3") {
            let (m, y, v) = (&p.f["m"], &p.f["y"], &p.f["v"]);
            let s: System<f64> = sys(m, Model::PN2);
            let pc = s.pieces(y, v, 2);
            // the close-pair point has large cancellations in double precision on both sides
            let tol = if n == 7 { 1.0e-7 } else { 1.0e-10 };
            assert!(rel_err(&pc.a0, &p.f["a0"]) < 1.0e-13, "a0 {}", rel_err(&pc.a0, &p.f["a0"]));
            assert!(rel_err(&pc.a1, &p.f["a1"]) < tol, "point {} a1 {:e}", n, rel_err(&pc.a1, &p.f["a1"]));
            assert!(rel_err(&pc.a2, &p.f["a2"]) < tol, "point {} a2 {:e}", n, rel_err(&pc.a2, &p.f["a2"]));
            let e0 = sys::<f64>(m, Model::Newton).energy(y, v);
            let e1 = sys::<f64>(m, Model::PN1).energy(y, v);
            let e2 = sys::<f64>(m, Model::PN2).energy(y, v);
            assert!(rel_err(&[e0, e1 - e0, e2 - e1], &p.f["E"]) < tol, "point {} E {:?} {:?}", n, [e0, e1 - e0, e2 - e1], p.f["E"]);
            // the same in double-double agrees with double precision to rounding, and carries more digits
            let sd: System<DD> = sys(m, Model::PN2);
            let yd: Vec<DD> = y.iter().map(|x| DD::from_f64(*x)).collect();
            let vd: Vec<DD> = v.iter().map(|x| DD::from_f64(*x)).collect();
            let pd = sd.pieces(&yd, &vd, 2);
            let a2d: Vec<f64> = pd.a2.iter().map(|x| x.to_f64()).collect();
            assert!(rel_err(&pc.a2, &a2d) < tol, "point {} dd {:e}", n, rel_err(&pc.a2, &a2d));
            assert!(rel_err(&a2d, &p.f["a2"]) < tol);
            n += 1;
        }
        assert_eq!(n, 8);
    }

    // Two-body 1PN, 2PN, 3PN terms against the transcription sims/two_body/lrr339.py
    #[test]
    fn pair_terms_against_lrr339_py() {
        let mut n = 0;
        for p in reference().iter().filter(|p| p.kind == "point2") {
            let (m, y, v) = (&p.f["m"], &p.f["y"], &p.f["v"]);
            let mut s: System<f64> = sys(m, Model::Pair2);
            s.rp0 = p.f["rp0"][0];
            let mut en = vec![];
            for k in 1..=3 {
                let (a, e) = s.pair_sum(k, y, v);
                assert!(rel_err(&a, &p.f[&format!("a{}", k)]) < 1.0e-12, "{}PN {:e}", k, rel_err(&a, &p.f[&format!("a{}", k)]));
                en.push(e);
            }
            assert!(rel_err(&en, &p.f["E"]) < 1.0e-12);
            n += 1;
        }
        assert_eq!(n, 4);
    }

    // With a negligible third mass (1e-30) the N-body Lagrangian code must give the two-body formulas for bodies 1
    // and 2: the generated Lagrangian gradient + Taylor-series time derivatives + order reduction against the
    // literature two-body 1PN and 2PN accelerations (two code paths that share nothing but the number types).
    #[test]
    fn two_body_limit_of_the_three_body_code() {
        let m = [1.5, 5.0 / 7.0, 1.0e-30];
        let y: Vec<DD> = [0.3, -0.2, 0.1, -2.0, -3.0, -6.0, 4.0, 1.0, -2.5].iter().map(|x| DD::from_f64(*x)).collect();
        let v: Vec<DD> = [0.3, -0.2, 0.5, -0.4, 0.1, 0.25, 0.7, 0.2, -0.1].iter().map(|x| DD::from_f64(*x)).collect();
        let s: System<DD> = sys(&m, Model::PN2);
        let pc = s.pieces(&y, &v, 2);
        let s2: System<DD> = sys(&m[..2], Model::Pair2);
        let (p1, _) = s2.pair_sum(1, &y[..6], &v[..6]);
        let (p2, _) = s2.pair_sum(2, &y[..6], &v[..6]);
        for i in 0..6 {
            assert!((pc.a1[i] - p1[i]).to_f64().abs() < 1.0e-26, "1PN {} {:e}", i, (pc.a1[i] - p1[i]).to_f64());
            assert!((pc.a2[i] - p2[i]).to_f64().abs() < 1.0e-25, "2PN {} {:e}", i, (pc.a2[i] - p2[i]).to_f64());
        }
    }
}
