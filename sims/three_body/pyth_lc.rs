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
//   (in the regularized equations they enter the perturbation P),  --pn-order 1|2 [1]: with --c, 1PN (EIH) or
//   1PN + 2PN (order-reduced N-body Lagrangian of pn::System), --method [gbs], --tol [1e-22], --tend [100],
//   --dt-out [= tend], --m a,b,c [3,4,5], --y0 x1,y1,z1,...  (z must be 0), --v0 [0],  --lc-r [0.05],
//   --grid 1: maps on a grid with four colourings, see grid_maps,  --batch 1: FTLE mode, see batch_ftle,  --pn-limit [0.05]: stop when 2M/(r c^2) of a pair exceeds it (1PN),
//   --max-wall seconds [0 = none]: stop a run after this wall-clock time,  --escape-stop 0|1 [0],  --dump 0|1 [0]: print `dump: t state(18)` (f64) at every multiple of dt-out,  --peri-rmax [0.1]: list every pericentre passage with distance below this
//   (line `peri: t pair_a pair_b h_z q` (q: pericentre distance of the osculating orbit at the step after the passage) where h_z = (r_a - r_b) x (v_a - v_b) is the signed relative angular
//   momentum, smooth across a collision),  --out prefix [none]: <out>.orb (t x0 y0 x1 y1 x2 y2 at every step).
// Summary: same `outcome:` and `final state:` lines as pyth (final state: 9 positions, 9 velocities).
use pn_eom::num_core::dd::DD;
use pn_eom::num_core::dual::Dual2;
use pn_eom::num_core::mp::Mp;
use pn_eom::num_core::real::Real;
use pn_eom::num_core::solver::Solver;
use pn_eom::pn::{newton_acc, newton_energy, Model, System};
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
thread_local! {
    // (1/c^2, PN order) override for the unit tests (each test runs in its own thread)
    static TEST_PN: std::cell::Cell<Option<(f64, usize)>> = std::cell::Cell::new(None);
}
fn c2inv() -> f64 {
    if let Some((k2, _)) = TEST_PN.with(|t| t.get()) {
        return k2;
    }
    *C2INV.get().unwrap_or(&0.0)
}
fn pn_order() -> usize {
    if let Some((_, o)) = TEST_PN.with(|t| t.get()) {
        return o;
    }
    *PN_ORDER.get().unwrap_or(&1)
}

// generated: EIH accelerations and their variations (docs/lc_scripts/gen_eih_var.py)
include!("eih_var_gen.rs");

// post-Newtonian order of the corrections (1: EIH formula below; 2: 1PN + 2PN from the order-reduced N-body Lagrangian
// of pn::System, generated code).  Set once from --pn-order.
static PN_ORDER: std::sync::OnceLock<usize> = std::sync::OnceLock::new();

// post-Newtonian part of the accelerations (everything beyond Newton) of the three bodies, planar components
fn pn_corr<T: Real>(m: &[T], p: &[[T; 2]; 3], v: &[[T; 2]; 3], k2: f64) -> [[T; 2]; 3] {
    if pn_order() < 2 {
        return eih_1pn(m, p, v, k2);
    }
    let sys: System<T> = System { m: m.to_vec(), g: T::one(), eps2: T::from_f64(k2), model: Model::PN2, rp0: T::one() };
    let mut y = vec![T::zero(); 9];
    let mut w = vec![T::zero(); 9];
    for b in 0..3 {
        for q in 0..2 {
            y[3 * b + q] = c(&p[b][q]);
            w[3 * b + q] = c(&v[b][q]);
        }
    }
    let pc = sys.pieces(&y, &w, 2);
    let e2 = T::from_f64(k2);
    let e4 = T::from_f64(k2 * k2);
    std::array::from_fn(|b| std::array::from_fn(|q| c(&e2) * c(&pc.a1[3 * b + q]) + c(&e4) * c(&pc.a2[3 * b + q])))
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
        let a1 = pn_corr(m, &p, &v, k2);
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
        let a1 = pn_corr(m, &pos, &vel, k2);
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
        PN_ORDER.set(get("pn-order", "1").parse().expect("--pn-order")).unwrap();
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
    if get("bench-eih", "0") == "1" {
        // speed of the EIH accelerations with two variations: dual numbers against the generated formulas
        let m = [3.0, 4.0, 5.0];
        let md: Vec<Dual2> = m.iter().map(|&z| Dual2 { v: z, d: [0.0, 0.0] }).collect();
        let p = [0.3, 1.1, -1.2, -0.4, 0.9, -0.8];
        let v = [0.2, -0.5, 0.7, 0.1, -0.3, 0.4];
        let dp = [[1.0, 0.0, 0.3, -0.2, 0.1, 0.5], [0.0, 1.0, -0.4, 0.6, 0.2, -0.1]];
        let dv = [[0.2, 0.1, -0.3, 0.4, 0.0, 0.7], [-0.5, 0.3, 0.1, 0.0, 0.6, -0.2]];
        let pd: [[Dual2; 2]; 3] = std::array::from_fn(|b| std::array::from_fn(|q| Dual2 { v: p[2 * b + q], d: [dp[0][2 * b + q], dp[1][2 * b + q]] }));
        let vd: [[Dual2; 2]; 3] = std::array::from_fn(|b| std::array::from_fn(|q| Dual2 { v: v[2 * b + q], d: [dv[0][2 * b + q], dv[1][2 * b + q]] }));
        let pf: [[f64; 2]; 3] = std::array::from_fn(|b| [p[2 * b], p[2 * b + 1]]);
        let vf: [[f64; 2]; 3] = std::array::from_fn(|b| [v[2 * b], v[2 * b + 1]]);
        let n = 2_000_000;
        let mut acc = 0.0;
        let t0 = Instant::now();
        for i in 0..n {
            let mut q = pf;
            q[0][0] += 1e-9 * (i % 7) as f64;
            let a = eih_1pn(&m, &q, &vf, 1.0);
            acc += a[0][0];
        }
        let t_plain = t0.elapsed().as_secs_f64();
        let t0 = Instant::now();
        for i in 0..n {
            let mut q = pd;
            q[0][0].v += 1e-9 * (i % 7) as f64;
            let a = eih_1pn(&md, &q, &vd, 1.0);
            acc += a[0][0].d[0];
        }
        let t_dual = t0.elapsed().as_secs_f64();
        let t0 = Instant::now();
        for i in 0..n {
            let mut q = p;
            q[0] += 1e-9 * (i % 7) as f64;
            let (_, d) = eih_var(&m, &q, &v, &dp, &dv);
            acc += d[0][0];
        }
        let t_gen = t0.elapsed().as_secs_f64();
        let a = eih_1pn(&md, &pd, &vd, 1.0);
        let (af, d) = eih_var(&m, &p, &v, &dp, &dv);
        let mut worst = 0.0f64;
        for b in 0..3 {
            for q in 0..2 {
                worst = worst.max((a[b][q].v - af[2 * b + q]).abs()).max((a[b][q].d[0] - d[0][2 * b + q]).abs()).max((a[b][q].d[1] - d[1][2 * b + q]).abs());
            }
        }
        // values side by side for the fixed state above
        println!("component            dual numbers            generated formulas      difference");
        for bb in 0..3 {
            for q in 0..2 {
                let lab = ["x", "y"][q];
                println!("a_{}{}          {:>22.15e}  {:>22.15e}  {:>9.1e}", bb + 1, lab, a[bb][q].v, af[2 * bb + q], (a[bb][q].v - af[2 * bb + q]).abs());
                println!("delta1 a_{}{}   {:>22.15e}  {:>22.15e}  {:>9.1e}", bb + 1, lab, a[bb][q].d[0], d[0][2 * bb + q], (a[bb][q].d[0] - d[0][2 * bb + q]).abs());
                println!("delta2 a_{}{}   {:>22.15e}  {:>22.15e}  {:>9.1e}", bb + 1, lab, a[bb][q].d[1], d[1][2 * bb + q], (a[bb][q].d[1] - d[1][2 * bb + q]).abs());
            }
        }
        // 10000 random states: largest relative difference
        let mut seed = 987654321u64;
        let mut rnd = || { seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); ((seed >> 11) as f64) / ((1u64 << 53) as f64) * 2.0 - 1.0 };
        let (mut w_val, mut w_var, mut sum_var, mut cnt) = (0.0f64, 0.0f64, 0.0f64, 0usize);
        for _ in 0..10000 {
            let pr: [f64; 6] = std::array::from_fn(|_| 2.0 * rnd());
            let vr: [f64; 6] = std::array::from_fn(|_| rnd());
            let dpr: [[f64; 6]; 2] = std::array::from_fn(|_| std::array::from_fn(|_| rnd()));
            let dvr: [[f64; 6]; 2] = std::array::from_fn(|_| std::array::from_fn(|_| rnd()));
            let pdr: [[Dual2; 2]; 3] = std::array::from_fn(|b| std::array::from_fn(|q| Dual2 { v: pr[2 * b + q], d: [dpr[0][2 * b + q], dpr[1][2 * b + q]] }));
            let vdr: [[Dual2; 2]; 3] = std::array::from_fn(|b| std::array::from_fn(|q| Dual2 { v: vr[2 * b + q], d: [dvr[0][2 * b + q], dvr[1][2 * b + q]] }));
            let ad = eih_1pn(&md, &pdr, &vdr, 1.0);
            let (ag, dg) = eih_var(&m, &pr, &vr, &dpr, &dvr);
            let sa = ag.iter().fold(0.0f64, |s, z| s.max(z.abs()));
            let sd = dg[0].iter().chain(dg[1].iter()).fold(0.0f64, |s, z| s.max(z.abs()));
            for b in 0..3 {
                for q in 0..2 {
                    w_val = w_val.max((ad[b][q].v - ag[2 * b + q]).abs() / sa);
                    for k in 0..2 {
                        let e = (ad[b][q].d[k] - dg[k][2 * b + q]).abs() / sd;
                        w_var = w_var.max(e);
                        sum_var += e;
                        cnt += 1;
                    }
                }
            }
        }
        println!("10000 random states: largest relative difference, accelerations {:.1e}, variations {:.1e} (mean {:.1e})", w_val, w_var, sum_var / cnt as f64);
        println!("EIH per call: plain f64 {:.0} ns, dual numbers {:.0} ns, generated formulas {:.0} ns   (largest difference dual vs generated {:.1e}; checksum {})",
                 t_plain / n as f64 * 1e9, t_dual / n as f64 * 1e9, t_gen / n as f64 * 1e9, worst, acc);
        return;
    }
    if get("grid", "0") == "1" {
        let nums = |k: &str| -> Vec<f64> { get(k, "").split(',').map(|z| z.trim().parse().expect("number")).collect() };
        let (gx, gy) = (nums("gx"), nums("gy"));
        assert!(gx.len() == 3 && gy.len() == 3, "--gx X0,X1,NX --gy Y0,Y1,NY");
        grid_maps(&o, [gx[0], gx[1]], gx[2] as usize, [gy[0], gy[1]], gy[2] as usize, get("threads", "2").parse().unwrap(),
                  &get("out", "grid"), get("px", "8").parse().unwrap(), get("vmax", "25").parse().unwrap(), get("render-only", "0") == "1", get("lattice", "0").parse().unwrap(), get("vmin", "0").parse().unwrap());
        return;
    }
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

// --grid 1: maps on a grid of initial positions of mass 3, computed and drawn here (no scripts).
//   --gx X0,X1,NX --gy Y0,Y1,NY   grid of (NX+1) x (NY+1) points,   --threads N [2],   --out PREFIX,
//   --tend T --dt-out D            frames at t = D, 2D, ..., T (hit exactly),
//   --px P [8]                     pixels per grid point in the pictures,   --vmax [25] top of the FTLE scale,
//   --render-only 1                draw the pictures from PREFIX.pts without computing.
//   --lattice S                    progressive refinement on a fixed fine lattice: the grid is every S-th point of a
//                                  lattice of NX*S by NY*S cells; the results are kept in PREFIX.bin (binary records:
//                                  lattice indices i*S, j*S as u16, then the values as f32), so a run with a smaller S
//                                  takes over the points of the coarser runs and computes only the points in between.
//                                  The pictures always have NX*S by NY*S pixels; a point not yet computed is drawn
//                                  with the value of the coarser point whose block contains it.
// Every point is integrated with dual numbers (d/dx3, d/dy3).  PREFIX.pts (text, appended, restartable) has one row
// per point: i j, then per frame ln(sigma) x0 y0 x1 y1 x2 y2 ("nan" after a stopped run).
// Pictures (binary PPM, one per frame and colouring; the y axis points up):
//   PREFIX_ftle_tNN.ppm   ln(sigma), green scale 0..vmax
//   PREFIX_pos3_tNN.ppm   position of mass 3: direction from the centre of mass -> hue, distance -> brightness
//   PREFIX_shape_tNN.ppm  shape of the triangle on the shape sphere: longitude -> hue, latitude -> lightness
//   PREFIX_pair_tNN.ppm   which pair is close: (r_min / r_pair)^2 as R = masses 3-4, G = 3-5, B = 4-5
// Grey: no value (run stopped by the 1PN validity limit or the wall-clock limit, or not computed yet).
fn grid_maps(o: &Opt, gx: [f64; 2], nx: usize, gy: [f64; 2], ny: usize, threads: usize, out: &str, px: usize, vmax: f64, render_only: bool, lattice: usize, vmin: f64) {
    use std::io::BufRead;
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::Mutex;
    let nf = (o.tend / o.dt_out).round().max(1.0) as usize;
    let npt = (nx + 1) * (ny + 1);
    const W: usize = 7;
    let mut data = vec![f32::NAN; npt * nf * W];
    let mut done = vec![false; npt];
    let pts = if lattice > 0 { format!("{}.bin", out) } else { format!("{}.pts", out) };
    let rec = 4 + 4 * nf * W;
    if lattice > 0 {
        use std::io::Read;
        if let Ok(f) = File::open(&pts) {
            let mut rd = std::io::BufReader::with_capacity(1 << 20, f);
            let mut buf = vec![0u8; rec];
            while rd.read_exact(&mut buf).is_ok() {
                let (li, lj) = (u16::from_le_bytes([buf[0], buf[1]]) as usize, u16::from_le_bytes([buf[2], buf[3]]) as usize);
                if li % lattice != 0 || lj % lattice != 0 || li / lattice > nx || lj / lattice > ny {
                    continue;
                }
                let k = (lj / lattice) * (nx + 1) + li / lattice;
                for q in 0..nf * W {
                    data[k * nf * W + q] = f32::from_le_bytes([buf[4 + 4 * q], buf[5 + 4 * q], buf[6 + 4 * q], buf[7 + 4 * q]]);
                }
                done[k] = true;
            }
        }
    } else if let Ok(f) = File::open(&pts) {
        for line in std::io::BufReader::new(f).lines() {
            let line = line.unwrap();
            let w: Vec<&str> = line.split_whitespace().collect();
            if w.len() != 2 + nf * W {
                continue;
            }
            let (i, j): (usize, usize) = (w[0].parse().unwrap(), w[1].parse().unwrap());
            if i > nx || j > ny {
                continue;
            }
            let k = j * (nx + 1) + i;
            for q in 0..nf * W {
                data[k * nf * W + q] = w[2 + q].parse().unwrap_or(f32::NAN);
            }
            done[k] = true;
        }
    }
    let todo: Vec<usize> = (0..npt).filter(|&k| !done[k]).collect();
    eprintln!("grid {} x {}, {} frames, {} points to compute ({} done)", nx + 1, ny + 1, nf, todo.len(), npt - todo.len());
    if !render_only && !todo.is_empty() {
        if let Some(dir) = std::path::Path::new(out).parent() {
            std::fs::create_dir_all(dir).ok();
        }
        let log = Mutex::new(std::fs::OpenOptions::new().create(true).append(true).open(&pts).expect("cannot open the .pts file"));
        let results: Mutex<(&mut Vec<f32>, &mut Vec<bool>)> = Mutex::new((&mut data, &mut done));
        let next = AtomicUsize::new(0);
        let t0 = Instant::now();
        let idx = [0usize, 1, 3, 4, 6, 7, 9, 10, 12, 13, 15, 16];
        std::thread::scope(|sc| {
            for _ in 0..threads.max(1) {
                sc.spawn(|| loop {
                    let q = next.fetch_add(1, Ordering::SeqCst);
                    if q >= todo.len() {
                        break;
                    }
                    let k = todo[q];
                    let (i, j) = (k % (nx + 1), k / (nx + 1));
                    let x = gx[0] + (gx[1] - gx[0]) * i as f64 / nx.max(1) as f64;
                    let y = gy[0] + (gy[1] - gy[0]) * j as f64 / ny.max(1) as f64;
                    let mut oo = o.clone();
                    oo.y0[0] = format!("{:.15}", x);
                    oo.y0[1] = format!("{:.15}", y);
                    oo.every_step = false;
                    oo.out = None; // no orbit files for the grid points
                    let vals: std::cell::RefCell<Vec<f32>> = std::cell::RefCell::new(Vec::with_capacity(nf * W));
                    let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                        integrate::<Dual2>(&oo, &|st: &mut Vec<Dual2>| {
                            st[0] = Dual2::seed(st[0].v, 0);
                            st[1] = Dual2::seed(st[1].v, 1);
                        }, true, &mut |_t, xs: &[Dual2]| {
                            let (mut a, mut b, mut c) = (0.0f64, 0.0f64, 0.0f64);
                            for &q in idx.iter() {
                                let (u, z) = (xs[q].d[0], xs[q].d[1]);
                                a += u * u;
                                b += u * z;
                                c += z * z;
                            }
                            let s2 = 0.5 * (a + c) + (0.25 * (a - c) * (a - c) + b * b).sqrt();
                            let mut v = vals.borrow_mut();
                            v.push((0.5 * s2.ln()) as f32);
                            for &q in &[0usize, 1, 3, 4, 6, 7] {
                                v.push(xs[q].v as f32);
                            }
                        });
                    }));
                    let mut v = vals.into_inner();
                    v.resize(nf * W, f32::NAN);
                    if lattice > 0 {
                        let mut b = Vec::with_capacity(rec);
                        b.extend_from_slice(&((i * lattice) as u16).to_le_bytes());
                        b.extend_from_slice(&((j * lattice) as u16).to_le_bytes());
                        for z in v.iter() {
                            b.extend_from_slice(&z.to_le_bytes());
                        }
                        log.lock().unwrap().write_all(&b).unwrap();
                    } else {
                        let line = format!("{} {} {}\n", i, j, v.iter().map(|z| format!("{:.6e}", z)).collect::<Vec<_>>().join(" "));
                        log.lock().unwrap().write_all(line.as_bytes()).unwrap();
                    }
                    {
                        let mut r = results.lock().unwrap();
                        r.0[k * nf * W..(k + 1) * nf * W].copy_from_slice(&v);
                        r.1[k] = true;
                    }
                    if (q + 1) % (if todo.len() > 100000 { 20000 } else { 50 }) == 0 || q + 1 == todo.len() {
                        let el = t0.elapsed().as_secs_f64();
                        eprintln!("  {} / {} points, {:.0} s elapsed, about {:.0} s left", q + 1, todo.len(), el, el / (q + 1) as f64 * (todo.len() - q - 1) as f64);
                    }
                });
            }
        });
    }
    // ---------- pictures ----------
    let masses: Vec<f64> = o.masses.iter().map(|z| z.parse().unwrap()).collect();
    let mt: f64 = masses.iter().sum();
    let stops: [[f64; 3]; 6] = [[0.0, 10.0, 5.0], [6.0, 54.0, 27.0], [13.0, 107.0, 51.0], [37.0, 168.0, 78.0], [127.0, 220.0, 106.0], [232.0, 255.0, 200.0]];
    let green = |v: f64| -> [u8; 3] {
        let z = ((v - vmin) / (vmax - vmin)).clamp(0.0, 1.0) * 5.0;
        let i = (z.floor() as usize).min(4);
        let f = z - i as f64;
        std::array::from_fn(|c| (stops[i][c] + f * (stops[i + 1][c] - stops[i][c])).round() as u8)
    };
    // hue in [0, 1), HSV and HLS to RGB
    let hsv = |h: f64, s: f64, v: f64| -> [u8; 3] {
        let h6 = (h - h.floor()) * 6.0;
        let (i, f) = (h6.floor() as i32 % 6, h6 - h6.floor());
        let (p, q, t) = (v * (1.0 - s), v * (1.0 - s * f), v * (1.0 - s * (1.0 - f)));
        let rgb = match i { 0 => [v, t, p], 1 => [q, v, p], 2 => [p, v, t], 3 => [p, q, v], 4 => [t, p, v], _ => [v, p, q] };
        std::array::from_fn(|c| (rgb[c] * 255.0).round().clamp(0.0, 255.0) as u8)
    };
    let hls = |h: f64, l: f64, s: f64| -> [u8; 3] {
        let v = if l <= 0.5 { l * (1.0 + s) } else { l + s - l * s };
        if v <= 0.0 {
            return [0, 0, 0];
        }
        hsv(h, 2.0 * (v - l) / v, v)
    };
    let tau = 2.0 * std::f64::consts::PI;
    let (wpx, hpx) = if lattice > 0 { (nx * lattice, ny * lattice) } else { ((nx + 1) * px, (ny + 1) * px) };
    // (i, j, side of the block in pixels): in lattice mode from the coarsest level to the finest, so that a finer
    // point overwrites the block of the coarser point around it
    let mut cells: Vec<(usize, usize, usize)> = Vec::new();
    if lattice > 0 {
        for m in (0..7).rev() {
            let st = 1usize << m;
            for j in (0..=ny).step_by(st) {
                for i in (0..=nx).step_by(st) {
                    if m == 6 || i % (2 * st) != 0 || j % (2 * st) != 0 {
                        cells.push((i, j, st * lattice));
                    }
                }
            }
        }
    } else {
        for j in 0..=ny {
            for i in 0..=nx {
                cells.push((i, j, px));
            }
        }
    }
    for f in 0..nf {
        let t = o.dt_out * (f + 1) as f64;
        let mut img = vec![vec![128u8; wpx * hpx * 3]; 4];
        {
            for &(i, j, side) in cells.iter() {
                let d = &data[(j * (nx + 1) + i) * nf * W + f * W..(j * (nx + 1) + i) * nf * W + (f + 1) * W];
                if !d[0].is_finite() {
                    if lattice > 0 && done[j * (nx + 1) + i] {
                        // computed but abandoned before this time: grey block
                        let (x0, y0) = (i * lattice, j * lattice);
                        for m in 0..4 {
                            for yy in y0..(y0 + side).min(hpx) {
                                let row = hpx - 1 - yy;
                                for xx in x0..(x0 + side).min(wpx) {
                                    let o3 = (row * wpx + xx) * 3;
                                    img[m][o3..o3 + 3].copy_from_slice(&[128, 128, 128]);
                                }
                            }
                        }
                    }
                    continue;
                }
                let p: [[f64; 2]; 3] = std::array::from_fn(|b| [d[1 + 2 * b] as f64, d[2 + 2 * b] as f64]);
                let com: [f64; 2] = std::array::from_fn(|c| (0..3).map(|b| masses[b] * p[b][c]).sum::<f64>() / mt);
                // 1 position of mass 3
                let (rx, ry) = (p[0][0] - com[0], p[0][1] - com[1]);
                let r3 = rx.hypot(ry);
                let c_pos = hsv(ry.atan2(rx) / tau, 0.85, 0.25 + 0.75 * ((1.0 + r3).ln() / 21.0f64.ln()).clamp(0.0, 1.0));
                // 2 shape sphere (mass-weighted Jacobi vectors z1, z2)
                let mu1 = masses[0] * masses[1] / (masses[0] + masses[1]);
                let mu2 = (masses[0] + masses[1]) * masses[2] / mt;
                let z1 = [mu1.sqrt() * (p[1][0] - p[0][0]), mu1.sqrt() * (p[1][1] - p[0][1])];
                let c01 = [(masses[0] * p[0][0] + masses[1] * p[1][0]) / (masses[0] + masses[1]), (masses[0] * p[0][1] + masses[1] * p[1][1]) / (masses[0] + masses[1])];
                let z2 = [mu2.sqrt() * (p[2][0] - c01[0]), mu2.sqrt() * (p[2][1] - c01[1])];
                let (n1, n2) = (z1[0] * z1[0] + z1[1] * z1[1], z2[0] * z2[0] + z2[1] * z2[1]);
                let w = [(n1 - n2) / (n1 + n2), 2.0 * (z1[0] * z2[0] + z1[1] * z2[1]) / (n1 + n2), 2.0 * (z1[0] * z2[1] - z1[1] * z2[0]) / (n1 + n2)];
                let c_shape = hls(w[1].atan2(w[0]) / tau, 0.5 + 0.4 * w[2], 0.9);
                // 3 which pair is close
                let dist = |a: usize, b: usize| (p[a][0] - p[b][0]).hypot(p[a][1] - p[b][1]);
                let dd = [dist(0, 1), dist(0, 2), dist(1, 2)];
                let rmin = dd[0].min(dd[1]).min(dd[2]);
                let c_pair: [u8; 3] = std::array::from_fn(|c| ((rmin / dd[c]).powi(2) * 255.0).round() as u8);
                let cols = [green(d[0] as f64), c_pos, c_shape, c_pair];
                if lattice > 0 {
                    let (x0, y0) = (i * lattice, j * lattice);
                    for (m, col) in cols.iter().enumerate() {
                        for yy in y0..(y0 + side).min(hpx) {
                            let row = hpx - 1 - yy;
                            for xx in x0..(x0 + side).min(wpx) {
                                let o3 = (row * wpx + xx) * 3;
                                img[m][o3..o3 + 3].copy_from_slice(col);
                            }
                        }
                    }
                    continue;
                }
                for (m, col) in cols.iter().enumerate() {
                    for yy in 0..px {
                        let row = (ny - j) * px + yy;
                        for xx in 0..px {
                            let o3 = (row * wpx + i * px + xx) * 3;
                            img[m][o3..o3 + 3].copy_from_slice(col);
                        }
                    }
                }
            }
        }
        for (m, name) in ["ftle", "pos3", "shape", "pair"].iter().enumerate() {
            let path = format!("{}_{}_t{:05.1}.ppm", out, name, t);
            let mut fo = BufWriter::new(File::create(&path).expect("cannot create the picture"));
            write!(fo, "P6\n{} {}\n255\n", wpx, hpx).unwrap();
            fo.write_all(&img[m]).unwrap();
        }
    }
    eprintln!("pictures written: {}_{{ftle,pos3,shape,pair}}_tNNN.N.ppm ({} x {} pixels, {} frames)", out, wpx, hpx, nf);
}

// Checks of the formulas of docs/lc_regularization.md (cargo test --release --bin pyth_lc).
#[cfg(test)]
mod tests {
    use super::*;
    use pn_eom::num_core::real::Field;

    // deterministic pseudo-random numbers in (-1, 1)
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> f64 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((self.0 >> 11) as f64) / ((1u64 << 53) as f64) * 2.0 - 1.0
        }
    }

    // a planar Cartesian state with the pair (i, j) close together
    fn state(rng: &mut Rng, i: usize, j: usize, k: usize, sep: f64) -> Vec<f64> {
        let mut x = vec![0.0; 18];
        let (cx, cy) = (rng.next(), rng.next());
        let (dx, dy) = (sep * rng.next(), sep * (0.3 + rng.next().abs()));
        x[3 * i] = cx + 0.5 * dx;
        x[3 * i + 1] = cy + 0.5 * dy;
        x[3 * j] = cx - 0.5 * dx;
        x[3 * j + 1] = cy - 0.5 * dy;
        x[3 * k] = cx + 2.0 + rng.next();
        x[3 * k + 1] = cy - 1.5 + rng.next();
        for b in 0..3 {
            x[9 + 3 * b] = 2.0 * rng.next();
            x[10 + 3 * b] = 2.0 * rng.next();
        }
        x
    }

    // The regularized equations are the Cartesian ones in other variables: for a regularized state y,
    // d/ds [Cartesian state(y)] = |u|^2 * rhs_cart(Cartesian state(y)),  dt/ds = |u|^2,
    // and h stays equal to the Kepler energy v^2/2 - (m_i + m_j)/r of the pair along the flow.
    // The derivative along the flow is taken exactly with dual numbers (y + eps y').
    fn check_reg_vs_cart(pn: Option<(f64, usize)>, tol: f64) {
        TEST_PN.with(|t| t.set(pn));
        let m = [3.0, 4.0, 5.0];
        let md: Vec<Dual2> = m.iter().map(|&z| Dual2::from_f64(z)).collect();
        let mut rng = Rng(12345);
        let mut worst = 0.0f64;
        for trial in 0..60 {
            let (i, j, k) = [(0, 1, 2), (0, 2, 1), (1, 2, 0), (2, 1, 0)][trial % 4];
            let xc = SmpVector::from_parts(0.7, state(&mut rng, i, j, k, 0.05));
            let xr = to_reg(&m, &xc, i, j, k);
            let dr = rhs_reg(&m, &xr, i, j, k);
            let rho = xr.vec[1] * xr.vec[1] + xr.vec[2] * xr.vec[2];
            let yd: Vec<Dual2> = xr.vec.iter().zip(dr.vec.iter()).map(|(&v, &d)| Dual2 { v, d: [d, 0.0] }).collect();
            let cd = from_reg(&md, &SmpVector::from_parts(Dual2::from_f64(0.0), yd.clone()), i, j, k);
            let fc = rhs_cart(&m, &xc);
            let scale = fc.vec.iter().fold(1.0f64, |a, b| a.max(b.abs()));
            for q in 0..18 {
                assert!((cd.vec[q].v - xc.vec[q]).abs() < 1e-12, "round trip");
                worst = worst.max((cd.vec[q].d[0] - rho * fc.vec[q]).abs() / (rho * scale));
            }
            // dt/ds = rho, and the time comes back
            assert!((cd.time.d[0] - rho).abs() < 1e-14 && (cd.time.v - 0.7).abs() < 1e-15);
            // h equals the Kepler energy and follows it along the flow
            let (rx, ry) = (cd.vec[3 * i] - cd.vec[3 * j], cd.vec[3 * i + 1] - cd.vec[3 * j + 1]);
            let (vx, vy) = (cd.vec[9 + 3 * i] - cd.vec[9 + 3 * j], cd.vec[10 + 3 * i] - cd.vec[10 + 3 * j]);
            let kep = (vx * vx + vy * vy).mul_ratio(1, 2) - Dual2::from_f64(m[i] + m[j]) / (rx * rx + ry * ry).sqrt();
            assert!((kep.v - yd[5].v).abs() < 1e-10 * kep.v.abs().max(1.0), "h = Kepler energy");
            worst = worst.max((kep.d[0] - yd[5].d[0]).abs() / (rho * scale * 10.0));
        }
        TEST_PN.with(|t| t.set(None));
        assert!(worst < tol, "largest relative difference {:e}", worst);
    }

    #[test]
    fn regularized_equations_newton() {
        check_reg_vs_cart(None, 1e-11);
    }
    #[test]
    fn regularized_equations_1pn() {
        check_reg_vs_cart(Some((1.0 / (30.0f64 * 30.0), 1)), 1e-11);
    }
    #[test]
    fn regularized_equations_2pn() {
        check_reg_vs_cart(Some((1.0 / (30.0f64 * 30.0), 2)), 1e-10);
    }

    // The EIH formula equals the 1PN acceleration of the order-reduced N-body Lagrangian (pn::System, generated from
    // sims/three_body/fokker_L.py); and the 2PN path returns 1PN + 2PN of the same code.
    #[test]
    fn eih_equals_lagrangian_1pn() {
        let m = vec![3.0, 4.0, 5.0];
        let k2 = 1.0 / (50.0f64 * 50.0);
        let mut rng = Rng(777);
        for _ in 0..40 {
            let x = state(&mut rng, 0, 1, 2, 1.5);
            let p: [[f64; 2]; 3] = std::array::from_fn(|b| [x[3 * b], x[3 * b + 1]]);
            let v: [[f64; 2]; 3] = std::array::from_fn(|b| [x[9 + 3 * b], x[10 + 3 * b]]);
            let a = eih_1pn(&m, &p, &v, k2);
            let sys: System<f64> = System { m: m.clone(), g: 1.0, eps2: k2, model: Model::PN1, rp0: 1.0 };
            let pc = sys.pieces(&x[..9], &x[9..], 1);
            let scale = pc.a1.iter().fold(0.0f64, |s, z| s.max(z.abs()));
            for b in 0..3 {
                for q in 0..2 {
                    assert!((a[b][q] - k2 * pc.a1[3 * b + q]).abs() < 1e-12 * k2 * scale, "EIH vs Lagrangian: {} {}", a[b][q], k2 * pc.a1[3 * b + q]);
                }
            }
            TEST_PN.with(|t| t.set(Some((k2, 2))));
            let a2 = pn_corr(&m, &p, &v, k2);
            TEST_PN.with(|t| t.set(None));
            let pc2 = sys.pieces(&x[..9], &x[9..], 2);
            for b in 0..3 {
                for q in 0..2 {
                    let r = k2 * pc2.a1[3 * b + q] + k2 * k2 * pc2.a2[3 * b + q];
                    assert!((a2[b][q] - r).abs() < 1e-13 * r.abs().max(1e-300));
                }
            }
        }
    }

    // fix_time: a Cartesian state X(p) given at a time t(p) that depends on the parameter is moved to the fixed time
    // value: dX/dp at fixed t = dX/dp - (dt/dp) dX/dt.  Checked on free-fall-like data built from rhs_cart itself.
    #[test]
    fn time_derivative_moved_into_state() {
        let m: Vec<Dual2> = [3.0, 4.0, 5.0].iter().map(|&z| Dual2::from_f64(z)).collect();
        let mut rng = Rng(99);
        let x0 = state(&mut rng, 0, 1, 2, 1.0);
        // X(p) = x0 + p * w taken at time t(p) = 1 + 0.3 p  (p = dual parameter 0)
        let w: Vec<f64> = (0..18).map(|q| if q % 3 == 2 { 0.0 } else { rng.next() }).collect();
        let xs: Vec<Dual2> = x0.iter().zip(w.iter()).map(|(&v, &d)| Dual2 { v, d: [d, 0.0] }).collect();
        let x = SmpVector::from_parts(Dual2 { v: 1.0, d: [0.3, 0.0] }, xs);
        let f = rhs_cart(&m, &x);
        let y = fix_time(&m, x.clone());
        assert!(y.time.d[0] == 0.0 && y.time.v == 1.0);
        for q in 0..18 {
            assert!((y.vec[q].v - x0[q]).abs() < 1e-15);
            assert!((y.vec[q].d[0] - (w[q] - 0.3 * f.vec[q].v)).abs() < 1e-12 * f.vec[q].v.abs().max(1.0));
        }
    }

    // The generated variations of the EIH accelerations (eih_var_gen.rs, symbolic derivatives) equal the derivatives
    // that the dual numbers carry through the EIH formula.
    #[test]
    fn eih_variations_equal_dual_numbers() {
        let m = [3.0, 4.0, 5.0];
        let md: Vec<Dual2> = m.iter().map(|&z| Dual2::from_f64(z)).collect();
        let mut rng = Rng(4242);
        for _ in 0..50 {
            let x = state(&mut rng, 0, 1, 2, 1.2);
            let p: [f64; 6] = std::array::from_fn(|q| x[3 * (q / 2) + q % 2]);
            let v: [f64; 6] = std::array::from_fn(|q| x[9 + 3 * (q / 2) + q % 2]);
            let dp: [[f64; 6]; 2] = std::array::from_fn(|_| std::array::from_fn(|_| rng.next()));
            let dv: [[f64; 6]; 2] = std::array::from_fn(|_| std::array::from_fn(|_| rng.next()));
            let pd: [[Dual2; 2]; 3] = std::array::from_fn(|b| std::array::from_fn(|q| Dual2 { v: p[2 * b + q], d: [dp[0][2 * b + q], dp[1][2 * b + q]] }));
            let vd: [[Dual2; 2]; 3] = std::array::from_fn(|b| std::array::from_fn(|q| Dual2 { v: v[2 * b + q], d: [dv[0][2 * b + q], dv[1][2 * b + q]] }));
            let a = eih_1pn(&md, &pd, &vd, 1.0);
            let (af, d) = eih_var(&m, &p, &v, &dp, &dv);
            let scale = af.iter().chain(d[0].iter()).chain(d[1].iter()).fold(1.0f64, |s, z| s.max(z.abs()));
            for b in 0..3 {
                for q in 0..2 {
                    assert!((a[b][q].v - af[2 * b + q]).abs() < 1e-12 * scale);
                    assert!((a[b][q].d[0] - d[0][2 * b + q]).abs() < 1e-11 * scale);
                    assert!((a[b][q].d[1] - d[1][2 * b + q]).abs() < 1e-11 * scale);
                }
            }
        }
    }
}
