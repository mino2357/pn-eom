// Planar Newtonian three-body problem with Levi-Civita regularization of close pairs (Pythagorean problem by default).
//
//   cargo run --release --bin pyth_lc -- --type dd --tol 1e-22 --tend 100 --y0 1.1759375,3.31759375,0,-2,-1,0,1,-1,0
//
// While two bodies i, j are much closer to each other than to the third body k, the state is
//   s-time:  t, u (complex, r_i - r_j = u^2), u' = du/ds, h (Kepler energy of the pair per unit reduced mass),
//            centre of mass of the pair and its velocity, position and velocity of k,
// with the time transformation dt = |r| ds (Levi-Civita 1920; Stiefel & Scheifele 1971, Sect. 9 for the planar case):
//   u'' = (h/2) u + (|u|^2/2) conj(u) P,   h' = 2 Re(conj(u u') P),   t' = |u|^2,
// where P = a_i - a_j is the relative acceleration due to k.  These equations are regular at u = 0: a binary
// collision is passed through smoothly (the pair bounces back along the line of approach).  Elsewhere the ordinary
// Cartesian equations are integrated.  Switching: the pair is regularized when its distance is below --lc-r and less
// than half its distance to the third body; it is released when its distance exceeds 2 lc-r or 0.8 times the
// distance to the third body.
//
// Options [defaults]: --type f64|dd|mp [dd] (--digits [100]),  --c speed of light: adds the 1PN (EIH) accelerations
//   (in the regularized equations they enter the perturbation P), --method [gbs], --tol [1e-22], --tend [100],
//   --dt-out [= tend], --m a,b,c [3,4,5], --y0 x1,y1,z1,...  (z must be 0), --v0 [0],  --lc-r [0.05],
//   --batch 1: FTLE mode, see batch_ftle,  --pn-limit [0.05]: stop when 2M/(r c^2) of a pair exceeds it (1PN),
//   --max-wall seconds [0 = none]: stop a run after this wall-clock time,  --escape-stop 0|1 [0],  --dump 0|1 [0]: print `dump: t state(18)` (f64) at every multiple of dt-out,  --peri-rmax [0.1]: list every pericentre passage with distance below this
//   (line `peri: t pair_a pair_b h_z q` (q: pericentre distance of the osculating orbit at the step after the passage) where h_z = (r_a - r_b) x (v_a - v_b) is the signed relative angular
//   momentum, smooth across a collision),  --out prefix [none]: <out>.orb (t x0 y0 x1 y1 x2 y2 at every step).
// Summary: same `outcome:` and `final state:` lines as pyth (final state: 9 positions, 9 velocities).
use pn_eom::num_core::dd::DD;
use pn_eom::num_core::dual::Dual2;
use pn_eom::num_core::mp::Mp;
use pn_eom::num_core::real::Real;
use pn_eom::num_core::solver::Solver;
use pn_eom::pn::{newton_acc, newton_energy};
use pn_eom::SmpVector;
use std::cell::RefCell;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::time::Instant;

#[derive(Clone)]
struct Opt {
    method: String,
    tol: f64,
    tend: f64,
    dt_out: f64,
    masses: Vec<String>,
    y0: Vec<String>,
    v0: Vec<String>,
    lc_r: f64,
    escape_stop: bool,
    dump: bool,
    // call the sink after every accepted step as well (batch mode with --frame-dt)
    every_step: bool,
    // stop when 2 M / (r c^2) exceeds this for a pair (1PN only) [0.05], and after this many seconds (0: no limit)
    pn_limit: f64,
    max_wall: f64,
    peri_rmax: f64,
    out: Option<String>,
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Mode {
    Cart,
    Reg(usize, usize, usize), // regularized pair (i, j), third body k
}

// ---------- conversions (state vectors) ----------
// Cartesian: time = t, vec = 9 positions + 9 velocities (3D layout, z = 0).
// Regularized: time = s, vec = [t, ur, ui, ur', ui', h, Xc, Yc, Vcx, Vcy, xk, yk, vkx, vky].

fn c<T: Real>(x: &T) -> T {
    x.clone()
}

fn to_reg<T: Real>(m: &[T], x: &SmpVector<T>, i: usize, j: usize, k: usize) -> SmpVector<T> {
    let p = &x.vec;
    let mb = c(&m[i]) + c(&m[j]);
    let (rx, ry) = (c(&p[3 * i]) - c(&p[3 * j]), c(&p[3 * i + 1]) - c(&p[3 * j + 1]));
    let (vx, vy) = (c(&p[9 + 3 * i]) - c(&p[9 + 3 * j]), c(&p[10 + 3 * i]) - c(&p[10 + 3 * j]));
    let r = (c(&rx) * c(&rx) + c(&ry) * c(&ry)).sqrt();
    // principal square root of rx + i ry
    let (ur, ui) = if rx.to_f64() >= 0.0 {
        let ur = ((c(&r) + c(&rx)).mul_ratio(1, 2)).sqrt();
        let ui = c(&ry) / (c(&ur) * T::int(2));
        (ur, ui)
    } else {
        let mut ui = ((c(&r) - c(&rx)).mul_ratio(1, 2)).sqrt();
        if ry.to_f64() < 0.0 {
            ui = -ui;
        }
        let ur = c(&ry) / (c(&ui) * T::int(2));
        (ur, ui)
    };
    // u' = v conj(u) / 2
    let upr = (c(&vx) * c(&ur) + c(&vy) * c(&ui)).mul_ratio(1, 2);
    let upi = (c(&vy) * c(&ur) - c(&vx) * c(&ui)).mul_ratio(1, 2);
    let h = (c(&vx) * c(&vx) + c(&vy) * c(&vy)).mul_ratio(1, 2) - c(&mb) / c(&r);
    let com = |o: usize| (c(&m[i]) * c(&p[o + 3 * i]) + c(&m[j]) * c(&p[o + 3 * j])) / c(&mb);
    let v = vec![
        c(&x.time), ur, ui, upr, upi, h,
        com(0), com(1), com(9), com(10),
        c(&p[3 * k]), c(&p[3 * k + 1]), c(&p[9 + 3 * k]), c(&p[10 + 3 * k]),
    ];
    SmpVector::from_parts(T::zero(), v)
}

// Cartesian positions (x, y of the three bodies) and relative quantities of a regularized state
fn reg_positions<T: Real>(m: &[T], y: &[T], i: usize, j: usize, k: usize) -> [[T; 2]; 3] {
    let (ur, ui) = (c(&y[1]), c(&y[2]));
    let rx = c(&ur) * c(&ur) - c(&ui) * c(&ui);
    let ry = (c(&ur) * c(&ui)).mul_ratio(2, 1);
    let mb = c(&m[i]) + c(&m[j]);
    let fi = c(&m[j]) / c(&mb);
    let fj = c(&m[i]) / c(&mb);
    let mut out: [[T; 2]; 3] = std::array::from_fn(|_| [T::zero(), T::zero()]);
    out[i] = [c(&y[6]) + c(&fi) * c(&rx), c(&y[7]) + c(&fi) * c(&ry)];
    out[j] = [c(&y[6]) - c(&fj) * c(&rx), c(&y[7]) - c(&fj) * c(&ry)];
    out[k] = [c(&y[10]), c(&y[11])];
    out
}

fn from_reg<T: Real>(m: &[T], x: &SmpVector<T>, i: usize, j: usize, k: usize) -> SmpVector<T> {
    let y = &x.vec;
    let pos = reg_positions(m, y, i, j, k);
    let (ur, ui, upr, upi) = (c(&y[1]), c(&y[2]), c(&y[3]), c(&y[4]));
    let rho = c(&ur) * c(&ur) + c(&ui) * c(&ui);
    // v = 2 u u' / |u|^2
    let vx = (c(&ur) * c(&upr) - c(&ui) * c(&upi)).mul_ratio(2, 1) / c(&rho);
    let vy = (c(&ur) * c(&upi) + c(&ui) * c(&upr)).mul_ratio(2, 1) / c(&rho);
    let mb = c(&m[i]) + c(&m[j]);
    let (fi, fj) = (c(&m[j]) / c(&mb), c(&m[i]) / c(&mb));
    let mut vel: [[T; 2]; 3] = std::array::from_fn(|_| [T::zero(), T::zero()]);
    vel[i] = [c(&y[8]) + c(&fi) * c(&vx), c(&y[9]) + c(&fi) * c(&vy)];
    vel[j] = [c(&y[8]) - c(&fj) * c(&vx), c(&y[9]) - c(&fj) * c(&vy)];
    vel[k] = [c(&y[12]), c(&y[13])];
    let mut v = vec![T::zero(); 18];
    for b in 0..3 {
        v[3 * b] = c(&pos[b][0]);
        v[3 * b + 1] = c(&pos[b][1]);
        v[9 + 3 * b] = c(&vel[b][0]);
        v[10 + 3 * b] = c(&vel[b][1]);
    }
    SmpVector::from_parts(c(&y[0]), v)
}

// ---------- right-hand sides ----------
// 1/c^2 (0: Newtonian).  Set once from --c.
static C2INV: std::sync::OnceLock<f64> = std::sync::OnceLock::new();
fn c2inv() -> f64 {
    *C2INV.get().unwrap_or(&0.0)
}

// 1PN (Einstein-Infeld-Hoffmann, harmonic gauge) part of the accelerations, multiplied by 1/c^2 (G = 1):
//   a_a^(1PN) = sum_b (m_b/r_ab^2) n_ab [-v_a^2 - 2 v_b^2 + 4 v_a.v_b + 3/2 (n_ab.v_b)^2 + 5 m_a/r_ab + 4 m_b/r_ab
//                                         + sum_{c != a,b} m_c (4/r_ac + 1/r_bc - r_ab/(2 r_bc^2) n_ab.n_bc)]
//             + sum_b (m_b/r_ab^2) [n_ab.(4 v_a - 3 v_b)] (v_a - v_b)
//             - 7/2 sum_b sum_{c != a,b} m_b m_c/(r_ab r_bc^2) n_bc,           n_ab = (x_a - x_b)/r_ab
fn eih_1pn<T: Real>(m: &[T], p: &[[T; 2]; 3], v: &[[T; 2]; 3], k2: f64) -> [[T; 2]; 3] {
    let dot = |a: &[T; 2], b: &[T; 2]| c(&a[0]) * c(&b[0]) + c(&a[1]) * c(&b[1]);
    // pair quantities for the three unordered pairs, signs for the ordered ones
    let mut r: [[T; 3]; 3] = std::array::from_fn(|_| std::array::from_fn(|_| T::one()));
    let mut n: [[[T; 2]; 3]; 3] = std::array::from_fn(|_| std::array::from_fn(|_| [T::zero(), T::zero()]));
    for a in 0..3 {
        for b in (a + 1)..3 {
            let d = [c(&p[a][0]) - c(&p[b][0]), c(&p[a][1]) - c(&p[b][1])];
            let rr = dot(&d, &d).sqrt();
            let nn = [c(&d[0]) / c(&rr), c(&d[1]) / c(&rr)];
            r[a][b] = c(&rr);
            r[b][a] = rr;
            n[b][a] = [-c(&nn[0]), -c(&nn[1])];
            n[a][b] = nn;
        }
    }
    let vv: [[T; 3]; 3] = std::array::from_fn(|a| std::array::from_fn(|b| dot(&v[a], &v[b])));
    let k = T::from_f64(k2);
    let mut out: [[T; 2]; 3] = std::array::from_fn(|_| [T::zero(), T::zero()]);
    for a in 0..3 {
        let mut acc = [T::zero(), T::zero()];
        for b in 0..3 {
            if b == a {
                continue;
            }
            let cc = 3 - a - b; // the third body
            let w = c(&m[b]) / (c(&r[a][b]) * c(&r[a][b]));
            let nv = dot(&n[a][b], &v[b]);
            let br = -c(&vv[a][a]) - vv[b][b].mul_ratio(2, 1) + vv[a][b].mul_ratio(4, 1) + (c(&nv) * c(&nv)).mul_ratio(3, 2)
                + c(&m[a]).mul_ratio(5, 1) / c(&r[a][b]) + c(&m[b]).mul_ratio(4, 1) / c(&r[a][b])
                + c(&m[cc]) * (T::int(4) / c(&r[a][cc]) + T::one() / c(&r[b][cc])
                    - c(&r[a][b]) / (c(&r[b][cc]) * c(&r[b][cc])).mul_ratio(2, 1) * dot(&n[a][b], &n[b][cc]));
            let w2 = (c(&m[b]) * c(&m[cc]) / (c(&r[a][b]) * c(&r[b][cc]) * c(&r[b][cc]))).mul_ratio(7, 2);
            let g = c(&n[a][b][0]) * (v[a][0].mul_ratio(4, 1) - v[b][0].mul_ratio(3, 1)) + c(&n[a][b][1]) * (v[a][1].mul_ratio(4, 1) - v[b][1].mul_ratio(3, 1));
            for q in 0..2 {
                acc[q] = c(&acc[q]) + c(&w) * (c(&br) * c(&n[a][b][q]) + c(&g) * (c(&v[a][q]) - c(&v[b][q]))) - c(&w2) * c(&n[b][cc][q]);
            }
        }
        out[a] = [c(&acc[0]) * c(&k), c(&acc[1]) * c(&k)];
    }
    out
}
fn rhs_cart<T: Real>(m: &[T], x: &SmpVector<T>) -> SmpVector<T> {
    let mut acc = newton_acc(m, &T::one(), &x.vec[..9]);
    let k2 = c2inv();
    if k2 > 0.0 {
        let p: [[T; 2]; 3] = std::array::from_fn(|b| [c(&x.vec[3 * b]), c(&x.vec[3 * b + 1])]);
        let v: [[T; 2]; 3] = std::array::from_fn(|b| [c(&x.vec[9 + 3 * b]), c(&x.vec[10 + 3 * b])]);
        let a1 = eih_1pn(m, &p, &v, k2);
        for b in 0..3 {
            acc[3 * b] = c(&acc[3 * b]) + c(&a1[b][0]);
            acc[3 * b + 1] = c(&acc[3 * b + 1]) + c(&a1[b][1]);
        }
    }
    let mut d = x.vec[9..].to_vec();
    d.extend(acc);
    SmpVector::from_parts(T::one(), d)
}

fn rhs_reg<T: Real>(m: &[T], x: &SmpVector<T>, i: usize, j: usize, k: usize) -> SmpVector<T> {
    let y = &x.vec;
    let (ur, ui, upr, upi, h) = (c(&y[1]), c(&y[2]), c(&y[3]), c(&y[4]), c(&y[5]));
    let rho = c(&ur) * c(&ur) + c(&ui) * c(&ui);
    let pos = reg_positions(m, y, i, j, k);
    // accelerations of i and j due to k, and of k due to i and j
    let pull = |a: usize, b: usize| -> [T; 2] {
        let dx = c(&pos[b][0]) - c(&pos[a][0]);
        let dy = c(&pos[b][1]) - c(&pos[a][1]);
        let r2 = c(&dx) * c(&dx) + c(&dy) * c(&dy);
        let w = c(&m[b]) / (c(&r2) * r2.sqrt());
        [c(&w) * dx, w * dy]
    };
    let (mut ai, mut aj, aki, akj) = (pull(i, k), pull(j, k), pull(k, i), pull(k, j));
    let mut ak = [c(&aki[0]) + c(&akj[0]), c(&aki[1]) + c(&akj[1])];
    let mb = c(&m[i]) + c(&m[j]);
    let k2 = c2inv();
    if k2 > 0.0 {
        // 1PN accelerations of all three bodies enter as perturbations (velocities from the regular variables)
        let vx = (c(&ur) * c(&upr) - c(&ui) * c(&upi)).mul_ratio(2, 1) / c(&rho);
        let vy = (c(&ur) * c(&upi) + c(&ui) * c(&upr)).mul_ratio(2, 1) / c(&rho);
        let (fi, fj) = (c(&m[j]) / c(&mb), c(&m[i]) / c(&mb));
        let mut vel: [[T; 2]; 3] = std::array::from_fn(|_| [T::zero(), T::zero()]);
        vel[i] = [c(&y[8]) + c(&fi) * c(&vx), c(&y[9]) + c(&fi) * c(&vy)];
        vel[j] = [c(&y[8]) - c(&fj) * c(&vx), c(&y[9]) - c(&fj) * c(&vy)];
        vel[k] = [c(&y[12]), c(&y[13])];
        let a1 = eih_1pn(m, &pos, &vel, k2);
        for q in 0..2 {
            ai[q] = c(&ai[q]) + c(&a1[i][q]);
            aj[q] = c(&aj[q]) + c(&a1[j][q]);
            ak[q] = c(&ak[q]) + c(&a1[k][q]);
        }
    }
    let px = c(&ai[0]) - c(&aj[0]);
    let py = c(&ai[1]) - c(&aj[1]);
    let acx = (c(&m[i]) * c(&ai[0]) + c(&m[j]) * c(&aj[0])) / c(&mb);
    let acy = (c(&m[i]) * c(&ai[1]) + c(&m[j]) * c(&aj[1])) / c(&mb);
    // conj(u) P
    let cpr = c(&ur) * c(&px) + c(&ui) * c(&py);
    let cpi = c(&ur) * c(&py) - c(&ui) * c(&px);
    let half_h = h.mul_ratio(1, 2);
    let half_rho = c(&rho).mul_ratio(1, 2);
    let uppr = c(&half_h) * c(&ur) + c(&half_rho) * cpr;
    let uppi = c(&half_h) * c(&ui) + c(&half_rho) * cpi;
    // w = u u'; h' = 2 Re(conj(w) P)
    let wr = c(&ur) * c(&upr) - c(&ui) * c(&upi);
    let wi = c(&ur) * c(&upi) + c(&ui) * c(&upr);
    let hp = (wr * px + wi * py).mul_ratio(2, 1);
    let d = vec![
        c(&rho), upr, upi, uppr, uppi, hp,
        c(&rho) * c(&y[8]), c(&rho) * c(&y[9]), c(&rho) * acx, c(&rho) * acy,
        c(&rho) * c(&y[12]), c(&rho) * c(&y[13]),
        c(&rho) * c(&ak[0]), c(&rho) * c(&ak[1]),
    ];
    SmpVector::from_parts(T::one(), d)
}

// ---------- diagnostics in f64 ----------
// positions, velocities (x, y per body) of any state
fn cart_f64<T: Real>(m: &[T], mode: Mode, x: &SmpVector<T>) -> (f64, [f64; 6], [f64; 6]) {
    let cs = match mode {
        Mode::Cart => x.clone(),
        Mode::Reg(i, j, k) => from_reg(m, x, i, j, k),
    };
    let p: [f64; 6] = std::array::from_fn(|q| cs.vec[3 * (q / 2) + q % 2].to_f64());
    let v: [f64; 6] = std::array::from_fn(|q| cs.vec[9 + 3 * (q / 2) + q % 2].to_f64());
    (cs.time.to_f64(), p, v)
}

// distance, r.v, h_z = r x v and Kepler energy per unit reduced mass of pair (a, b); for the regularized pair these
// come from the regular variables (r.v = 2 Re(conj(u) u'), h_z = 2 Im(conj(u) u'), smooth through a collision)
fn pair_info<T: Real>(mode: Mode, x: &SmpVector<T>, p: &[f64; 6], v: &[f64; 6], m: &[f64], a: usize, b: usize) -> (f64, f64, f64, f64) {
    if let Mode::Reg(i, j, _) = mode {
        if (i, j) == (a, b) || (i, j) == (b, a) {
            let y: Vec<f64> = x.vec[1..6].iter().map(|z| z.to_f64()).collect();
            let rho = y[0] * y[0] + y[1] * y[1];
            return (rho, 2.0 * (y[0] * y[2] + y[1] * y[3]), 2.0 * (y[0] * y[3] - y[1] * y[2]), y[4]);
        }
    }
    let (dx, dy) = (p[2 * a] - p[2 * b], p[2 * a + 1] - p[2 * b + 1]);
    let (dvx, dvy) = (v[2 * a] - v[2 * b], v[2 * a + 1] - v[2 * b + 1]);
    let r = dx.hypot(dy);
    (r, dx * dvx + dy * dvy, dx * dvy - dy * dvx, 0.5 * (dvx * dvx + dvy * dvy) - (m[a] + m[b]) / r)
}

// pericentre distance of the osculating Kepler orbit
fn peri_q(mb: f64, hz: f64, hk: f64) -> f64 {
    let e = (1.0 + 2.0 * hk * hz * hz / (mb * mb)).max(0.0).sqrt();
    hz * hz / (mb * (1.0 + e))
}

// escape test of pyth.rs (planar)
fn escape_state(m: &[f64], p: &[f64; 6], v: &[f64; 6]) -> Option<(usize, f64, f64, f64, f64)> {
    for i in 0..3 {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        let mb = m[j] + m[k];
        let rel = |c: usize| p[2 * i + c] - (m[j] * p[2 * j + c] + m[k] * p[2 * k + c]) / mb;
        let vel = |c: usize| v[2 * i + c] - (m[j] * v[2 * j + c] + m[k] * v[2 * k + c]) / mb;
        let r = rel(0).hypot(rel(1));
        let e = 0.5 * (vel(0).powi(2) + vel(1).powi(2)) - (m[i] + mb) / r;
        let rv = rel(0) * vel(0) + rel(1) * vel(1);
        let (dx, dy) = (p[2 * j] - p[2 * k], p[2 * j + 1] - p[2 * k + 1]);
        let (wx, wy) = (v[2 * j] - v[2 * k], v[2 * j + 1] - v[2 * k + 1]);
        let sep = dx.hypot(dy);
        let eb = 0.5 * (wx * wx + wy * wy) - mb / sep;
        if e > 0.0 && rv > 0.0 && eb < 0.0 && r > 15.0 && sep < r / 5.0 {
            let a = -mb / (2.0 * eb);
            if 2.0 * a < r / 5.0 {
                return Some((i, (2.0 * e).sqrt(), vel(1).atan2(vel(0)).to_degrees(), a, r));
            }
        }
    }
    None
}

// which mode the state should be in (with hysteresis)
fn wanted_mode(cur: Mode, p: &[f64; 6], lc_r: f64) -> Mode {
    let d = |a: usize, b: usize| (p[2 * a] - p[2 * b]).hypot(p[2 * a + 1] - p[2 * b + 1]);
    match cur {
        Mode::Reg(i, j, k) => {
            let r = d(i, j);
            if r > 2.0 * lc_r || r > 0.8 * d(i, k).min(d(j, k)) {
                Mode::Cart
            } else {
                cur
            }
        }
        Mode::Cart => {
            let pairs = [(0, 1, 2), (0, 2, 1), (1, 2, 0)];
            let (i, j, k) = *pairs.iter().min_by(|a, b| d(a.0, a.1).partial_cmp(&d(b.0, b.1)).unwrap()).unwrap();
            let r = d(i, j);
            if r < lc_r && r < 0.5 * d(i, k).min(d(j, k)) {
                Mode::Reg(i, j, k)
            } else {
                Mode::Cart
            }
        }
    }
}

// Time derivative moved into the state: a Cartesian state whose time carries a derivative (it came from the regularized
// time t(s)) is replaced by the state at the fixed time value, X - tau dX/dt with tau = t - value(t).
fn fix_time<T: Real>(m: &[T], xc: SmpVector<T>) -> SmpVector<T> {
    let tau = xc.time.clone() - xc.time.value();
    let d = rhs_cart(m, &xc);
    let v: Vec<T> = xc.vec.iter().zip(d.vec.iter()).map(|(a, b)| a.clone() - tau.clone() * b.clone()).collect();
    SmpVector::from_parts(xc.time.value(), v)
}

fn run<T: Real>(o: &Opt) {
    integrate::<T>(o, &|_| {}, false, &mut |_, _| {});
}

// seed: modifies the initial state (e.g. seeds derivatives); sink(t, Cartesian state) at every multiple of dt-out
fn integrate<T: Real>(o: &Opt, seed: &dyn Fn(&mut Vec<T>), quiet: bool, sink: &mut dyn FnMut(f64, &[T])) {
    let parse = |v: &Vec<String>| -> Vec<T> { v.iter().map(|z| T::parse_decimal(z)).collect() };
    let m = parse(&o.masses);
    let mut state = parse(&o.y0);
    state.extend(parse(&o.v0));
    assert!(m.len() == 3 && state.len() == 18);
    for b in 0..3 {
        assert!(state[3 * b + 2].to_f64() == 0.0 && state[11 + 3 * b].to_f64() == 0.0, "planar motion only");
    }
    seed(&mut state);
    let mf: Vec<f64> = m.iter().map(|z| z.to_f64()).collect();
    let energy = |x: &SmpVector<T>| newton_energy(&m, &T::one(), &x.vec[..9], &x.vec[9..]);
    let mut x = SmpVector::from_parts(T::zero(), state);
    let e0 = energy(&x);
    let mut orb = o.out.as_ref().map(|p| {
        if let Some(dir) = std::path::Path::new(p).parent() {
            std::fs::create_dir_all(dir).ok();
        }
        let mut f = BufWriter::new(File::create(format!("{}.orb", p)).expect("cannot create output file"));
        writeln!(f, "# t  x0 y0  x1 y1  x2 y2  mode(0 = Cartesian, 1 + pair index)").unwrap();
        f
    });
    let mut mode = Mode::Cart;
    let mut n_steps = 0i64;
    let mut n_reg = 0i64;
    let mut n_switch = 0i64;
    let peri: RefCell<Vec<(f64, usize, usize, f64, f64)>> = RefCell::new(Vec::new()); // t, a, b, h_z, q
    let mut rmin = [(f64::INFINITY, 0.0f64); 3];
    let mut escaped: Option<(usize, f64, f64, f64, f64, f64)> = None;
    let t_start = Instant::now();
    // stop for the post-Newtonian validity limit or the wall-clock limit (batch mode)
    let abort: std::cell::Cell<Option<String>> = std::cell::Cell::new(None);
    let pairs = [(0usize, 1usize), (0, 2), (1, 2)];
    let n_out = (o.tend / o.dt_out).round().max(1.0) as i64;
    let dt0 = T::from_f64(1.0e-3);
    let mut sol_c: Solver<T> = Solver::new(&o.method, dt0.clone(), 1.0, o.tol, o.tol);
    let mut sol_r: Solver<T> = Solver::new(&o.method, dt0.clone(), 1.0, o.tol, o.tol);
    let mut stop_all = false;

    // per-step bookkeeping shared by both modes; returns true to interrupt (mode change or escape)
    let check = |mode: Mode, old: &SmpVector<T>, new: &SmpVector<T>, escaped: &mut Option<(usize, f64, f64, f64, f64, f64)>,
                     orb: &mut Option<BufWriter<File>>, rmin: &mut [(f64, f64); 3]|
     -> (bool, Mode) {
        let (t0, p0, v0) = cart_f64(&m, mode, old);
        let (t1, p1, v1) = cart_f64(&m, mode, new);
        let _ = t0;
        for (q, &(a, b)) in pairs.iter().enumerate() {
            let (r0, rv0, _, _) = pair_info(mode, old, &p0, &v0, &mf, a, b);
            let (r1, rv1, h1, k1) = pair_info(mode, new, &p1, &v1, &mf, a, b);
            if r1 < rmin[q].0 {
                rmin[q] = (r1, t1);
            }
            if rv0 < 0.0 && rv1 >= 0.0 {
                let r = r0.min(r1);
                if r < o.peri_rmax {
                    peri.borrow_mut().push((t1, a, b, h1, peri_q(mf[a] + mf[b], h1, k1)));
                }
            }
        }
        if let Some(f) = orb.as_mut() {
            let md = match mode {
                Mode::Cart => 0,
                Mode::Reg(i, j, _) => 1 + pairs.iter().position(|&p| p == (i.min(j), i.max(j))).unwrap(),
            };
            writeln!(f, "{:.12} {:.10e} {:.10e} {:.10e} {:.10e} {:.10e} {:.10e} {}", t1, p1[0], p1[1], p1[2], p1[3], p1[4], p1[5], md).unwrap();
        }
        if escaped.is_none() {
            if let Some((i, vinf, dir, a, r)) = escape_state(&mf, &p1, &v1) {
                *escaped = Some((i, vinf, dir, a, r, t1));
                if o.escape_stop {
                    return (true, mode);
                }
            }
        }
        let k2 = c2inv();
        if k2 > 0.0 {
            for &(a, b) in pairs.iter() {
                let r = (p1[2 * a] - p1[2 * b]).hypot(p1[2 * a + 1] - p1[2 * b + 1]);
                if 2.0 * (mf[a] + mf[b]) * k2 / r > o.pn_limit {
                    abort.set(Some(format!("1PN limit 2M/(r c^2) > {} for bodies {} and {} at t = {:.6}", o.pn_limit, a, b, t1)));
                    return (true, mode);
                }
            }
        }
        if o.max_wall > 0.0 && t_start.elapsed().as_secs_f64() > o.max_wall {
            abort.set(Some(format!("wall-clock limit at t = {:.6}", t1)));
            return (true, mode);
        }
        let w = wanted_mode(mode, &p1, o.lc_r);
        (w != mode, w)
    };

    'outer: for kout in 1..=n_out {
        let target = T::from_f64(o.dt_out) * T::int(kout);
        loop {
            // physical time of the current state
            let t_now = match mode {
                Mode::Cart => x.time.clone(),
                Mode::Reg(..) => x.vec[0].clone(),
            };
            if (target.clone() - t_now.clone()).to_f64() <= 1.0e-30_f64.max(100.0 * T::epsilon() * target.to_f64()) {
                break;
            }
            let mut next_mode = mode;
            let mut interrupted = false;
            match mode {
                Mode::Cart => {
                    let rhs = |z: &SmpVector<T>| rhs_cart(&m, z);
                    x = sol_c.solve_to_end_time_until(target.clone(), rhs, &x, |a, b| {
                        n_steps += 1;
                        if o.every_step {
                            sink(b.time.to_f64(), &b.vec);
                        }
                        let (stop, w) = check(mode, a, b, &mut escaped, &mut orb, &mut rmin);
                        if stop {
                            next_mode = w;
                            interrupted = true;
                        }
                        stop
                    });
                }
                Mode::Reg(i, j, k) => {
                    let rhs = |z: &SmpVector<T>| rhs_reg(&m, z, i, j, k);
                    let mut last_old: Option<SmpVector<T>> = None;
                    let mut passed = false;
                    let s_far = x.time.clone() + T::from_f64(1.0e12);
                    x = sol_r.solve_to_end_time_until(s_far, rhs, &x, |a, b| {
                        n_steps += 1;
                        n_reg += 1;
                        if b.vec[0].clone() > target.clone() {
                            passed = true;
                            last_old = Some(a.clone());
                            return true;
                        }
                        if o.every_step {
                            let xc = fix_time(&m, from_reg(&m, b, i, j, k));
                            sink(xc.time.to_f64(), &xc.vec);
                        }
                        let (stop, w) = check(mode, a, b, &mut escaped, &mut orb, &mut rmin);
                        if stop {
                            next_mode = w;
                            interrupted = true;
                        }
                        stop
                    });
                    if passed {
                        // hit the target time from the last state before it: secant iteration in s
                        let a = last_old.unwrap();
                        let rho_a = c(&a.vec[1]) * c(&a.vec[1]) + c(&a.vec[2]) * c(&a.vec[2]);
                        let mut s_lo = a.time.clone();
                        let mut t_lo = a.vec[0].clone();
                        let mut s_hi = x.time.clone();
                        let mut t_hi = x.vec[0].clone();
                        let mut s_try = c(&s_lo) + (c(&target) - c(&t_lo)) / rho_a;
                        let mut best = a.clone();
                        for _ in 0..60 {
                            if !(s_try > s_lo && s_try < s_hi) {
                                s_try = (c(&s_lo) + c(&s_hi)).mul_ratio(1, 2);
                            }
                            let mut sv: Solver<T> = Solver::new(&o.method, c(&s_try) - c(&a.time), 1.0, o.tol, o.tol);
                            let y = sv.solve_to_end_time_with(c(&s_try), rhs, &a, |_, _| {});
                            let ty = y.vec[0].clone();
                            let err = (c(&ty) - c(&target)).to_f64();
                            best = y;
                            if err.abs() <= 1.0e3 * T::epsilon() * target.to_f64().abs().max(1.0) {
                                break;
                            }
                            if err < 0.0 {
                                s_lo = c(&s_try);
                                t_lo = ty;
                            } else {
                                s_hi = c(&s_try);
                                t_hi = ty;
                            }
                            s_try = c(&s_lo) + (c(&s_hi) - c(&s_lo)) * (c(&target) - c(&t_lo)) / (c(&t_hi) - c(&t_lo));
                        }
                        x = best;
                        // set the value of t to the target, keeping its derivative (dual numbers)
                        x.vec[0] = x.vec[0].clone() - (x.vec[0].value() - target.clone());
                    }
                }
            }
            {
                let ab = abort.take();
                if let Some(msg) = ab {
                    abort.set(Some(msg));
                    stop_all = true;
                    break 'outer;
                }
            }
            if o.escape_stop && escaped.is_some() {
                stop_all = true;
                break 'outer;
            }
            if interrupted && next_mode != mode {
                // switch representation
                let xc = match mode {
                    Mode::Cart => x.clone(),
                    Mode::Reg(i, j, k) => fix_time(&m, from_reg(&m, &x, i, j, k)),
                };
                x = match next_mode {
                    Mode::Cart => xc,
                    Mode::Reg(i, j, k) => to_reg(&m, &xc, i, j, k),
                };
                mode = next_mode;
                n_switch += 1;
                match mode {
                    Mode::Cart => sol_c.set_delta_t(T::from_f64(1.0e-4)),
                    Mode::Reg(..) => sol_r.set_delta_t(T::from_f64(1.0e-3)),
                }
            }
        }
        {
            let xc = match mode {
                Mode::Cart => x.clone(),
                Mode::Reg(i, j, k) => fix_time(&m, from_reg(&m, &x, i, j, k)),
            };
            sink(target.to_f64(), &xc.vec);
            if o.dump {
            println!("  dump: {:.6} {}", target.to_f64(), xc.vec.iter().map(|z| format!("{:.17e}", z.to_f64())).collect::<Vec<_>>().join(" "));
            }
        }
    }
    if quiet {
        return;
    }
    let xc = match mode {
        Mode::Cart => x.clone(),
        Mode::Reg(i, j, k) => fix_time(&m, from_reg(&m, &x, i, j, k)),
    };
    let de = ((energy(&xc) - e0.clone()) / e0.abs()).to_f64();
    println!("# Pythagorean problem, Newton, Levi-Civita regularization of close pairs, numbers {}, method {}, tol {:e}, lc-r {}", T::type_name(), o.method, o.tol, o.lc_r);
    println!(
        "  t_end = {:.4}{}  steps {} (regularized {})  mode switches {}  wall time {:.1} s",
        xc.time.to_f64(),
        if stop_all { match abort.take() { Some(m) => format!(" (STOPPED: {})", m), None => " (STOPPED: escape)".to_string() } } else { String::new() },
        n_steps,
        n_reg,
        n_switch,
        t_start.elapsed().as_secs_f64()
    );
    println!("  (E - E0)/|E0| at the end = {:.3e}   (E0 = {:.12})", de, e0.to_f64());
    for (q, (a, b)) in pairs.iter().enumerate() {
        println!("  closest approach of bodies {} and {} (masses {} and {}): r = {:.6e} at t = {:.6}", a, b, mf[*a], mf[*b], rmin[q].0, rmin[q].1);
    }
    for (t, a, b, h, r) in peri.borrow().iter() {
        println!("  peri: {:.9} {} {} {:.12e} {:.6e}", t, a, b, h, r);
    }
    match escaped {
        Some((i, vinf, dir, a, r, t)) => println!(
            "  outcome: escape body {} mass {} v_inf {:.6} direction {:.3} pair_a {:.6} R {:.3} t_detect {:.4}",
            i, mf[i], vinf, dir, a, r, t
        ),
        None => println!("  outcome: none"),
    }
    println!("  final state: {}", xc.vec.iter().map(|z| z.to_decimal()).collect::<Vec<_>>().join(" "));
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut kv: HashMap<String, String> = HashMap::new();
    let mut i = 0;
    while i < args.len() {
        let key = args[i].trim_start_matches("--").to_string();
        let val = args.get(i + 1).unwrap_or_else(|| panic!("missing value for --{}", key)).clone();
        kv.insert(key, val);
        i += 2;
    }
    let get = |k: &str, d: &str| kv.get(k).cloned().unwrap_or_else(|| d.to_string());
    let list = |s: String| -> Vec<String> { s.split(',').map(|z| z.trim().to_string()).collect() };
    let tend: f64 = get("tend", "100").parse().unwrap();
    if let Some(cs) = kv.get("c") {
        let cv: f64 = cs.parse().expect("--c");
        C2INV.set(1.0 / (cv * cv)).unwrap();
    }
    let o = Opt {
        method: get("method", "gbs"),
        tol: get("tol", "1e-22").parse().unwrap(),
        tend,
        dt_out: get("dt-out", &tend.to_string()).parse().unwrap(),
        masses: list(get("m", "3,4,5")),
        y0: list(get("y0", "1,3,0,-2,-1,0,1,-1,0")),
        v0: list(get("v0", "0,0,0,0,0,0,0,0,0")),
        lc_r: get("lc-r", "0.05").parse().unwrap(),
        escape_stop: get("escape-stop", "0") == "1",
        dump: get("dump", "0") == "1",
        every_step: false,
        pn_limit: get("pn-limit", "0.05").parse().unwrap(),
        max_wall: get("max-wall", "0").parse().unwrap(),
        peri_rmax: get("peri-rmax", "0.1").parse().unwrap(),
        out: kv.get("out").cloned(),
    };
    if get("batch", "0") == "1" {
        let fdt: f64 = get("frame-dt", &o.dt_out.to_string()).parse().unwrap();
        batch_ftle(&o, fdt, get("u16", "0") == "1");
        return;
    }
    match get("type", "dd").as_str() {
        "f64" => run::<f64>(&o),
        "dd" => run::<DD>(&o),
        "mp" => {
            let digits: usize = get("digits", "100").parse().unwrap();
            Mp::set_digits(digits);
            run::<Mp>(&o)
        }
        t => panic!("unknown type {}", t),
    }
}

// --batch 1: read lines "i j x3 y3" from standard input; for each, integrate with dual numbers seeded with
// d/dx3 and d/dy3 and write to standard output (binary, little endian): i (u32), j (u32), then ln(sigma) at
// t = F, 2F, ..., tend with F = --frame-dt [dt-out], sigma = largest singular value of d(planar positions and
// velocities)/d(x3, y3).  ln(sigma) is evaluated after every accepted step and interpolated linearly in t to the
// frame times (so that a fine frame spacing does not shorten the steps).  Values: f32, or with --u16 1 as
// u16 = round((ln sigma + 5) * 1000) (65535 = missing).  A failed run gives NaN / 65535 from the failure on.
fn batch_ftle(o: &Opt, frame_dt: f64, as_u16: bool) {
    use std::io::BufRead;
    let n_out = (o.tend / frame_dt).round().max(1.0) as usize;
    let stdout = std::io::stdout();
    let mut out = std::io::BufWriter::new(stdout.lock());
    let idx = [0usize, 1, 3, 4, 6, 7, 9, 10, 12, 13, 15, 16];
    for line in std::io::stdin().lock().lines() {
        let line = line.unwrap();
        let w: Vec<&str> = line.split_whitespace().collect();
        if w.len() < 4 {
            continue;
        }
        let (i, j): (u32, u32) = (w[0].parse().unwrap(), w[1].parse().unwrap());
        let mut oo = o.clone();
        oo.y0[0] = w[2].to_string();
        oo.y0[1] = w[3].to_string();
        oo.dt_out = oo.tend;
        oo.every_step = true;
        // (t, ln sigma) after every step
        let samples: std::cell::RefCell<Vec<(f64, f64)>> = std::cell::RefCell::new(vec![(0.0, 0.0)]);
        let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            integrate::<Dual2>(&oo, &|st: &mut Vec<Dual2>| {
                st[0] = Dual2::seed(st[0].v, 0);
                st[1] = Dual2::seed(st[1].v, 1);
            }, true, &mut |t, xs: &[Dual2]| {
                let (mut a, mut b, mut c) = (0.0f64, 0.0f64, 0.0f64);
                for &q in idx.iter() {
                    let (u, z) = (xs[q].d[0], xs[q].d[1]);
                    a += u * u;
                    b += u * z;
                    c += z * z;
                }
                let s2 = 0.5 * (a + c) + (0.25 * (a - c) * (a - c) + b * b).sqrt();
                let mut sm = samples.borrow_mut();
                if t > sm.last().unwrap().0 {
                    sm.push((t, 0.5 * s2.ln()));
                }
            });
        }));
        let sm = samples.into_inner();
        let mut vals: Vec<f32> = Vec::with_capacity(n_out);
        let mut q = 0usize;
        for k in 1..=n_out {
            let t = frame_dt * k as f64;
            while q + 1 < sm.len() && sm[q + 1].0 < t {
                q += 1;
            }
            if q + 1 >= sm.len() {
                // beyond the last sample: exact end point or a failed run
                let last = sm[sm.len() - 1];
                vals.push(if (last.0 - t).abs() < 1e-9 * t.max(1.0) { last.1 as f32 } else { f32::NAN });
                continue;
            }
            let (t0, v0) = sm[q];
            let (t1, v1) = sm[q + 1];
            vals.push((v0 + (v1 - v0) * (t - t0) / (t1 - t0)) as f32);
        }
        out.write_all(&i.to_le_bytes()).unwrap();
        out.write_all(&j.to_le_bytes()).unwrap();
        for v in vals {
            if as_u16 {
                let u: u16 = if v.is_finite() { ((v as f64 + 5.0) * 1000.0).round().clamp(0.0, 65534.0) as u16 } else { 65535 };
                out.write_all(&u.to_le_bytes()).unwrap();
            } else {
                out.write_all(&v.to_le_bytes()).unwrap();
            }
        }
        out.flush().unwrap();
    }
}
