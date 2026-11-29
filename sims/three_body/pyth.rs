// Pythagorean three-body problem (G = 1, masses 3, 4, 5 at rest at the vertices of a 3-4-5 triangle):
// long-time integration with Newtonian gravity, 1PN, 2PN (and 2PN + two-body 3PN terms).
//
//   cargo run --release --bin pyth -- --model 2pn --c 3000 --type dd --method gbs --tol 1e-22 --tend 100 --out run/c3000_2pn
//
// Options (defaults in brackets):
//   --model  N | 1pn | 2pn | 3pn-pair | 2pn-pair | pair1 | pair2   [N]
//            3pn-pair = 2PN + two-body 3PN terms (incomplete 3PN); 2pn-pair = 1PN + two-body 2PN terms (diagnostic)
//   --c      speed of light (G = 1 units)                        required unless the model is N
//   --type   f64 | dd | mp                              [dd]    mp: --digits decimal digits [100]
//   --method gbs | dop54 | rkf78 | dp87 | verner98 | feagin108 | feagin1210 | feagin1412   [gbs]
//   --tol    relative and absolute tolerance per step   [1e-22]
//   --tend   end time [100],  --dt-out  spacing of the checkpoints [0.0625]
//   --dy i:delta   add delta to component i (0..8) of the initial positions (for sensitivity studies)
//   --m a,b,c            masses [3,4,5];  --y0 x1,y1,z1,...,z3  initial positions [1,3,0,-2,-1,0,1,-1,0];
//   --v0 vx1,...,vz3     initial velocities [all 0]   (decimal strings, read in the number type of the run;
//                        the 1PN/2PN code and the closest-approach labels assume three bodies)
//   --escape-stop 1      stop as soon as one body has escaped (see `escape_state`); the summary always ends with a
//                        line `outcome: ...` giving the escaper, its asymptotic speed and direction, and the time
//   --out    prefix of the output files; without it only the summary is printed
//   --ref file.dat   compare the final state with the checkpoint of the same time in another run (in the number type
//                    of this run) and print the largest position and velocity differences
//
// Output files:
//   <out>.dat    checkpoints at multiples of dt-out, all digits of the number type:  t  y(9)  v(9)
//   <out>.orb    points for plotting (double precision): accepted steps subdivided by quintic Hermite interpolation
//   <out>.steps  one line per accepted step:  t  dt  r01  r02  r12  vmax  (E - E0)/|E0|
use pn_eom::num_core::dd::DD;
use pn_eom::num_core::mp::Mp;
use pn_eom::num_core::real::Real;
use pn_eom::num_core::solver::Solver;
use pn_eom::pn::{Model, System};
use pn_eom::SmpVector;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::time::Instant;

struct Opt {
    model: Model,
    c: Option<f64>,
    method: String,
    tol: f64,
    tend: f64,
    dt_out: f64,
    out: Option<String>,
    dy: Vec<(usize, String)>,
    reference: Option<String>,
    masses: Vec<String>,
    y0: Vec<String>,
    v0: Vec<String>,
    escape_stop: bool,
}

// Escape test on a state (positions p[0..9], velocities p[9..18], planar motion assumed for the direction).
// Body i has escaped if, relative to the centre of mass of the other two,
//   - its two-body energy is positive and it is receding,
//   - its distance R exceeds 15 and five times the separation of the other two,
//   - the other two are bound to each other with apocentre distance below R/5.
// Under these conditions the pair acts on the third body nearly as a point mass (the neglected tidal term is of
// relative order (pair size / R)^2 < 0.04 and decreasing), so the hyperbolic escape is final for practical purposes.
// Returns (index of the escaper, asymptotic speed, direction of motion in degrees, semi-major axis of the pair, R).
fn escape_state(m: &[f64], p: &[f64]) -> Option<(usize, f64, f64, f64, f64)> {
    for i in 0..3 {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        let mb = m[j] + m[k];
        let rel = |c: usize| p[3 * i + c] - (m[j] * p[3 * j + c] + m[k] * p[3 * k + c]) / mb;
        let vel = |c: usize| p[9 + 3 * i + c] - (m[j] * p[9 + 3 * j + c] + m[k] * p[9 + 3 * k + c]) / mb;
        let r = (rel(0).powi(2) + rel(1).powi(2) + rel(2).powi(2)).sqrt();
        let v2 = vel(0).powi(2) + vel(1).powi(2) + vel(2).powi(2);
        let e = 0.5 * v2 - (m[i] + mb) / r;
        let rv = rel(0) * vel(0) + rel(1) * vel(1) + rel(2) * vel(2);
        let d: Vec<f64> = (0..3).map(|c| p[3 * j + c] - p[3 * k + c]).collect();
        let w: Vec<f64> = (0..3).map(|c| p[9 + 3 * j + c] - p[9 + 3 * k + c]).collect();
        let sep = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let eb = 0.5 * (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]) - mb / sep;
        if e > 0.0 && rv > 0.0 && eb < 0.0 && r > 15.0 && sep < r / 5.0 {
            let a = -mb / (2.0 * eb);
            if 2.0 * a < r / 5.0 {
                return Some((i, (2.0 * e).sqrt(), vel(1).atan2(vel(0)).to_degrees(), a, r));
            }
        }
    }
    None
}

// quintic Hermite interpolation from position, velocity, acceleration at both ends of a step (s in 0..1)
fn hermite5(s: f64, h: f64, p0: f64, v0: f64, a0: f64, p1: f64, v1: f64, a1: f64) -> f64 {
    let (s2, s3) = (s * s, s * s * s);
    let (s4, s5) = (s3 * s, s3 * s2);
    let h00 = 1.0 - 10.0 * s3 + 15.0 * s4 - 6.0 * s5;
    let h01 = s - 6.0 * s3 + 8.0 * s4 - 3.0 * s5;
    let h02 = 0.5 * s2 - 1.5 * s3 + 1.5 * s4 - 0.5 * s5;
    let h10 = 10.0 * s3 - 15.0 * s4 + 6.0 * s5;
    let h11 = -4.0 * s3 + 7.0 * s4 - 3.0 * s5;
    let h12 = 0.5 * s3 - s4 + 0.5 * s5;
    h00 * p0 + h01 * h * v0 + h02 * h * h * a0 + h10 * p1 + h11 * h * v1 + h12 * h * h * a1
}

fn run<T: Real>(o: &Opt) {
    let parse = |v: &Vec<String>| -> Vec<T> { v.iter().map(|z| T::parse_decimal(z)).collect() };
    let m = parse(&o.masses);
    let mut y0 = parse(&o.y0);
    for (i, d) in &o.dy {
        y0[*i] = y0[*i].clone() + T::parse_decimal(d);
    }
    let mut state = y0;
    state.extend(parse(&o.v0));
    assert!(m.len() == 3 && state.len() == 18, "three masses, nine positions and nine velocities are expected");
    let mass_f: Vec<f64> = m.iter().map(|z| z.to_f64()).collect();
    let sys: System<T> = System::new(m, T::one(), o.c.map(T::from_f64), o.model);
    let rhs = |x: &SmpVector<T>| sys.rhs(x);
    let energy = |x: &SmpVector<T>| sys.energy(&x.vec[..9], &x.vec[9..]);

    let mut files = o.out.as_ref().map(|p| {
        if let Some(dir) = std::path::Path::new(p).parent() {
            std::fs::create_dir_all(dir).ok();
        }
        let mk = |ext: &str| BufWriter::new(File::create(format!("{}.{}", p, ext)).expect("cannot create output file"));
        (mk("dat"), mk("orb"), mk("steps"))
    });
    let header = format!(
        "# Pythagorean problem: model {:?}, c = {:?}, numbers {}, method {}, tol {:e}",
        o.model, o.c, T::type_name(), o.method, o.tol
    );
    if let Some((dat, orb, steps)) = files.as_mut() {
        writeln!(dat, "{}\n# t  y(9)  v(9)", header).unwrap();
        writeln!(orb, "{}\n# t  x0 y0  x1 y1  x2 y2", header).unwrap();
        writeln!(steps, "{}\n# t  dt  r01  r02  r12  vmax  (E-E0)/|E0|", header).unwrap();
    }

    let mut x = SmpVector::from_parts(T::zero(), state);
    let e0 = energy(&x);
    let mut solver: Solver<T> = Solver::new(&o.method, T::from_f64(1.0e-3), 1.0, o.tol, o.tol);
    let pairs = [(0usize, 1usize), (0, 2), (1, 2)];
    let mut rmin = [(f64::INFINITY, 0.0f64); 3];
    // osculating two-body elements of each pair at the accepted step where the pair was closest:
    // (distance at that step, periapsis distance q, signed angular momentum h_z per unit reduced mass, time)
    let mut osc = [(f64::INFINITY, 0.0f64, 0.0f64, 0.0f64); 3];
    let mut vmax = (0.0f64, 0.0f64);
    let mut de_max = 0.0f64;
    let mut stopped: Option<String> = None;
    let mut escaped: Option<(usize, f64, f64, f64, f64, f64)> = None;
    let write_dat = |dat: &mut BufWriter<File>, x: &SmpVector<T>| {
        let mut s = x.time.to_decimal();
        for z in &x.vec {
            s.push(' ');
            s.push_str(&z.to_decimal());
        }
        writeln!(dat, "{}", s).unwrap();
    };
    if let Some((dat, _, _)) = files.as_mut() {
        write_dat(dat, &x);
    }
    let t_start = Instant::now();
    let n_out = (o.tend / o.dt_out).round() as i64;
    let c_stop = o.c.unwrap_or(f64::INFINITY);
    'outer: for k in 1..=n_out {
        let t_next = T::from_f64(o.dt_out) * T::int(k);
        x = solver.solve_to_end_time_until(t_next, rhs, &x, |old, new| {
            if stopped.is_some() {
                return true;
            }
            let (f0, f1) = (rhs(old), rhs(new));
            let g = |v: &SmpVector<T>| -> Vec<f64> { v.vec.iter().map(|z| z.to_f64()).collect() };
            let (p0, p1, d0, d1) = (g(old), g(new), g(&f0), g(&f1));
            let (t0, t1) = (old.time.to_f64(), new.time.to_f64());
            let h = t1 - t0;
            // subdivide so that no body moves more than 0.004 between plotted points
            let speed = (0..3).map(|b| (p0[9 + 3 * b].hypot(p0[10 + 3 * b])).max(p1[9 + 3 * b].hypot(p1[10 + 3 * b]))).fold(0.0, f64::max);
            let nsub = ((speed * h / 0.004).ceil() as usize).clamp(1, 400);
            for j in 1..=nsub {
                let s = j as f64 / nsub as f64;
                let pos: Vec<f64> = (0..9).map(|i| hermite5(s, h, p0[i], p0[9 + i], d0[9 + i], p1[i], p1[9 + i], d1[9 + i])).collect();
                for (q, (a, b)) in pairs.iter().enumerate() {
                    let r = ((pos[3 * a] - pos[3 * b]).powi(2) + (pos[3 * a + 1] - pos[3 * b + 1]).powi(2) + (pos[3 * a + 2] - pos[3 * b + 2]).powi(2)).sqrt();
                    if r < rmin[q].0 {
                        rmin[q] = (r, t0 + s * h);
                    }
                }
                if let Some((_, orb, _)) = files.as_mut() {
                    writeln!(orb, "{:.10} {:.9e} {:.9e} {:.9e} {:.9e} {:.9e} {:.9e}", t0 + s * h, pos[0], pos[1], pos[3], pos[4], pos[6], pos[7]).unwrap();
                }
            }
            for (q, (a, b)) in pairs.iter().enumerate() {
                // relative position and velocity in the number type of the run (h suffers cancellation)
                let dx = new.vec[3 * a].clone() - new.vec[3 * b].clone();
                let dy = new.vec[3 * a + 1].clone() - new.vec[3 * b + 1].clone();
                let dvx = new.vec[9 + 3 * a].clone() - new.vec[9 + 3 * b].clone();
                let dvy = new.vec[10 + 3 * a].clone() - new.vec[10 + 3 * b].clone();
                let r = (dx.clone() * dx.clone() + dy.clone() * dy.clone()).sqrt().to_f64();
                if r < osc[q].0 {
                    let h = (dx * dvy.clone() - dy * dvx.clone()).to_f64();
                    let v2 = (dvx.clone() * dvx + dvy.clone() * dvy).to_f64();
                    let mu = mass_f[*a] + mass_f[*b];
                    let ecc = (1.0 + 2.0 * (0.5 * v2 - mu / r) * h * h / (mu * mu)).max(0.0).sqrt();
                    osc[q] = (r, h * h / (mu * (1.0 + ecc)), h, t1);
                }
            }
            let vm = (0..3).map(|b| (p1[9 + 3 * b].powi(2) + p1[10 + 3 * b].powi(2) + p1[11 + 3 * b].powi(2)).sqrt()).fold(0.0, f64::max);
            if vm > vmax.0 {
                vmax = (vm, t1);
            }
            let de = ((energy(new) - e0.clone()) / e0.abs()).to_f64();
            de_max = de_max.max(de.abs());
            if let Some((_, _, steps)) = files.as_mut() {
                let r = |a: usize, b: usize| ((p1[3 * a] - p1[3 * b]).powi(2) + (p1[3 * a + 1] - p1[3 * b + 1]).powi(2) + (p1[3 * a + 2] - p1[3 * b + 2]).powi(2)).sqrt();
                writeln!(steps, "{:.12} {:.4e} {:.6e} {:.6e} {:.6e} {:.6e} {:.4e}", t1, h, r(0, 1), r(0, 2), r(1, 2), vm, de).unwrap();
            }
            if vm >= c_stop {
                stopped = Some(format!("a speed reached c at t = {:.6}", t1));
            }
            if escaped.is_none() {
                if let Some((i, vinf, dir, a, r)) = escape_state(&mass_f, &p1) {
                    escaped = Some((i, vinf, dir, a, r, t1));
                    if o.escape_stop {
                        stopped = Some(format!("body {} escaped, detected at t = {:.6}", i, t1));
                    }
                }
            }
            stopped.is_some()
        });
        if let Some((dat, _, _)) = files.as_mut() {
            write_dat(dat, &x);
        }
        if stopped.is_some() {
            break 'outer;
        }
    }
    println!("{}", header);
    println!(
        "  t_end = {:.4}{}  steps {} (rejected {})  rhs evaluations {}  wall time {:.1} s",
        x.time.to_f64(),
        stopped.map(|s| format!(" (STOPPED: {})", s)).unwrap_or_default(),
        solver.get_num_of_steps(),
        solver.get_num_of_dt_switch(),
        solver.get_num_of_func(),
        t_start.elapsed().as_secs_f64()
    );
    println!("  max |E - E0|/|E0| = {:.3e}   (E0 = {:.12})", de_max, e0.to_f64());
    for (q, (a, b)) in pairs.iter().enumerate() {
        println!("  closest approach of bodies {} and {} (masses {} and {}): r = {:.6e} at t = {:.6}", a, b, mass_f[*a], mass_f[*b], rmin[q].0, rmin[q].1);
    }
    for (q, (a, b)) in pairs.iter().enumerate() {
        println!(
            "  osculating orbit of masses {} and {} at their closest step (t = {:.6}, r = {:.3e}): periapsis q = {:.6e}, h_z = {:.6e}",
            mass_f[*a], mass_f[*b], osc[q].3, osc[q].0, osc[q].1, osc[q].2
        );
    }
    println!("  largest speed {:.6} at t = {:.6}", vmax.0, vmax.1);
    if let Some(path) = &o.reference {
        let text = std::fs::read_to_string(path).expect("cannot read the reference file");
        let mut found = false;
        for line in text.lines().filter(|l| !l.starts_with('#')) {
            let w: Vec<&str> = line.split_whitespace().collect();
            if w.len() == 19 && (w[0].parse::<f64>().unwrap() - x.time.to_f64()).abs() < 1.0e-9 {
                let d = |i: usize| (x.vec[i].clone() - T::parse_decimal(w[i + 1])).to_f64().abs();
                let dp = (0..9).map(d).fold(0.0, f64::max);
                let dv = (9..18).map(d).fold(0.0, f64::max);
                println!("  difference from {}: positions {:.3e}, velocities {:.3e}", path, dp, dv);
                found = true;
            }
        }
        if !found {
            println!("  no checkpoint at t = {} in {}", x.time.to_f64(), path);
        }
    }
    match escaped {
        Some((i, vinf, dir, a, r, t)) => println!(
            "  outcome: escape body {} mass {} v_inf {:.6} direction {:.3} pair_a {:.6} R {:.3} t_detect {:.4}",
            i, mass_f[i], vinf, dir, a, r, t
        ),
        None => println!("  outcome: none"),
    }
    println!("  final state: {}", x.vec.iter().map(|z| z.to_decimal()).collect::<Vec<_>>().join(" "));
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut kv: HashMap<String, String> = HashMap::new();
    let mut dy: Vec<(usize, String)> = Vec::new();
    let mut i = 0;
    while i < args.len() {
        let key = args[i].trim_start_matches("--").to_string();
        let val = args.get(i + 1).unwrap_or_else(|| panic!("missing value for --{}", key)).clone();
        if key == "dy" {
            let (a, b) = val.split_once(':').expect("--dy i:delta");
            dy.push((a.parse().expect("component index"), b.to_string()));
        } else {
            kv.insert(key, val);
        }
        i += 2;
    }
    let get = |k: &str, d: &str| kv.get(k).cloned().unwrap_or_else(|| d.to_string());
    let model = Model::parse(&get("model", "N"));
    let c = kv.get("c").map(|s| s.parse::<f64>().expect("--c"));
    if model != Model::Newton && c.is_none() {
        panic!("--c is required for post-Newtonian models");
    }
    let o = Opt {
        model,
        c: if model == Model::Newton { None } else { c },
        method: get("method", "gbs"),
        tol: get("tol", "1e-22").parse().expect("--tol"),
        tend: get("tend", "100").parse().expect("--tend"),
        dt_out: get("dt-out", "0.0625").parse().expect("--dt-out"),
        out: kv.get("out").cloned(),
        dy,
        reference: kv.get("ref").cloned(),
        masses: get("m", "3,4,5").split(',').map(|z| z.to_string()).collect(),
        y0: get("y0", "1,3,0,-2,-1,0,1,-1,0").split(',').map(|z| z.to_string()).collect(),
        v0: get("v0", "0,0,0,0,0,0,0,0,0").split(',').map(|z| z.to_string()).collect(),
        escape_stop: get("escape-stop", "0") == "1",
    };
    match get("type", "dd").as_str() {
        "f64" => run::<f64>(&o),
        "dd" => run::<DD>(&o),
        "mp" => {
            Mp::set_digits(get("digits", "100").parse().expect("--digits"));
            run::<Mp>(&o)
        }
        t => panic!("unknown number type {} (f64, dd, mp)", t),
    }
}
