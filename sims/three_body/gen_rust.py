"""Generate the Rust right-hand-side code pn/lagr_gen.rs and pn/pair_gen.rs.   One-off code generator (not a simulation).

  python3 sims/three_body/gen_rust.py            (needs sympy; about a minute)

lagr_gen.rs : for N = 3, the 1PN and 2PN parts L2, L4 of the harmonic-gauge Fokker Lagrangian built by fokker_L.py,
              together with their gradients with respect to positions, velocities and accelerations.
              The gradient is obtained here by reverse-mode differentiation of the expression graph (cost of the
              gradient: a small multiple of the cost of L, independent of the number of variables).
              Time derivatives are NOT generated: the Rust side evaluates the gradient on truncated Taylor series.
pair_gen.rs : the two-body 1PN, 2PN and 3PN accelerations and energies of the single literature transcription
              sims/two_body/lrr339.py (Blanchet, Living Rev. Relativ., arXiv:1310.1528v6, eqs. (339), (340)),
              evaluated on symbols and split by PN order.

The generated functions are generic over the number type (trait Field: f64, double-double, Taylor series, ...).
Rational coefficients stay exact (F::ratio(p, q)), so nothing is rounded to double precision."""
import os, sys, time, types, importlib.util
import numpy as np, sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fokker_L import build, G as Gs, t

# ------------------------------------------------------------------ expression graph with hash-consing
class Graph:
    def __init__(self):
        self.nodes = []; self.index = {}
    def mk(self, *key):
        i = self.index.get(key)
        if i is None:
            i = len(self.nodes); self.nodes.append(key); self.index[key] = i
        return i
    def var(self, name): return self.mk('var', name)
    def const(self, p, q=1):
        r = sp.Rational(p, q); return self.mk('const', int(r.p), int(r.q))
    def isconst(self, a): return self.nodes[a][0] == 'const'
    def cval(self, a): return sp.Rational(self.nodes[a][1], self.nodes[a][2])
    def add(self, a, b):
        if self.isconst(a) and self.isconst(b): c = self.cval(a) + self.cval(b); return self.const(c.p, c.q)
        if self.isconst(a) and self.cval(a) == 0: return b
        if self.isconst(b) and self.cval(b) == 0: return a
        return self.mk('add', min(a, b), max(a, b))
    def sub(self, a, b):
        if self.isconst(a) and self.isconst(b): c = self.cval(a) - self.cval(b); return self.const(c.p, c.q)
        if self.isconst(b) and self.cval(b) == 0: return a
        if self.isconst(a) and self.cval(a) == 0: return self.neg(b)
        return self.mk('sub', a, b)
    def neg(self, a):
        if self.isconst(a): c = -self.cval(a); return self.const(c.p, c.q)
        if self.nodes[a][0] == 'neg': return self.nodes[a][1]
        return self.mk('neg', a)
    def scale(self, a, r):
        r = sp.Rational(r)
        if r == 1: return a
        if r == 0: return self.const(0)
        if r == -1: return self.neg(a)
        if self.isconst(a): c = self.cval(a) * r; return self.const(c.p, c.q)
        if self.nodes[a][0] == 'scale': return self.scale(self.nodes[a][1], r * sp.Rational(self.nodes[a][2], self.nodes[a][3]))
        return self.mk('scale', a, int(r.p), int(r.q))
    def mul(self, a, b):
        if self.isconst(a): return self.scale(b, self.cval(a))
        if self.isconst(b): return self.scale(a, self.cval(b))
        return self.mk('mul', min(a, b), max(a, b))
    def div(self, a, b):
        if self.isconst(b): return self.scale(a, 1 / self.cval(b))
        if self.isconst(a) and self.cval(a) == 0: return a
        return self.mk('div', a, b)
    def sqrt(self, a): return self.mk('sqrt', a)
    def ln(self, a): return self.mk('ln', a)
    def powi(self, a, n):
        assert n >= 1
        r = None; base = a
        while n:
            if n & 1: r = base if r is None else self.mul(r, base)
            n >>= 1
            if n: base = self.mul(base, base)
        return r
    # ---- from sympy
    def from_sympy(self, ex, env):
        memo = {}
        def conv(e):
            if e in memo: return memo[e]
            if e.is_Symbol: r = env[e]
            elif e.is_Rational: r = self.const(e.p, e.q)
            elif e is sp.pi: r = self.var('PI')
            elif e.is_Add:
                r = None
                for a in e.args:
                    c, rest = a.as_coeff_Mul()
                    if rest == 1: term, sgn = self.const(c.p, c.q), 1
                    elif c < 0: term, sgn = self.scale(conv(rest), -c), -1
                    else: term, sgn = self.scale(conv(rest), c), 1
                    r = (term if sgn > 0 else self.neg(term)) if r is None else (self.add(r, term) if sgn > 0 else self.sub(r, term))
            elif e.is_Mul:
                c, rest = e.as_coeff_Mul()
                num = None; den = None
                for f in sp.Mul.make_args(rest):
                    if f.is_Pow and f.exp.is_Rational and f.exp < 0:
                        d = conv(sp.Pow(f.base, -f.exp)); den = d if den is None else self.mul(den, d)
                    else:
                        n_ = conv(f); num = n_ if num is None else self.mul(num, n_)
                if num is None: num = self.const(1)
                r = num if den is None else self.div(num, den)
                r = self.scale(r, c)
            elif e.is_Pow:
                b, x = e.base, e.exp
                assert x.is_Rational and x.q in (1, 2), e
                if x < 0: r = self.div(self.const(1), conv(sp.Pow(b, -x)))
                elif x.q == 1: r = self.powi(conv(b), int(x))
                else: r = self.powi(self.sqrt(conv(b)), int(x.p))
            elif e.func is sp.log: r = self.ln(conv(e.args[0]))
            else: raise ValueError(f'unsupported: {e.func}')
            memo[e] = r; return r
        return conv(ex)
    # ---- reverse mode: gradient of node `out` with respect to the nodes `wrt`
    def grad(self, out, wrt):
        adj = {out: self.const(1)}
        n0 = out
        def acc(a, g):
            adj[a] = g if a not in adj else self.add(adj[a], g)
        for i in range(n0, -1, -1):
            if i not in adj: continue
            g = adj[i]; nd = self.nodes[i]; k = nd[0]
            if k == 'add': acc(nd[1], g); acc(nd[2], g)
            elif k == 'sub': acc(nd[1], g); acc(nd[2], self.neg(g))
            elif k == 'neg': acc(nd[1], self.neg(g))
            elif k == 'scale': acc(nd[1], self.scale(g, sp.Rational(nd[2], nd[3])))
            elif k == 'mul': acc(nd[1], self.mul(g, nd[2])); acc(nd[2], self.mul(g, nd[1]))
            elif k == 'div':
                q = self.div(g, nd[2]); acc(nd[1], q); acc(nd[2], self.neg(self.mul(q, i)))
            elif k == 'sqrt': acc(nd[1], self.scale(self.div(g, i), sp.Rational(1, 2)))
            elif k == 'ln': acc(nd[1], self.div(g, nd[1]))
        return [adj.get(w, self.const(0)) for w in wrt]
    # ---- Rust statements computing the nodes `outs`
    def emit(self, outs, varexpr):
        need = set(); stack = list(outs)
        while stack:
            i = stack.pop()
            if i in need: continue
            need.add(i)
            for a in self.nodes[i][1:]:
                if isinstance(a, int) and self.nodes[i][0] not in ('const', 'var') and not (self.nodes[i][0] == 'scale' and a is not self.nodes[i][1]):
                    stack.append(a)
        # The body is split into functions of CHUNK statements (see `chunked`): compile time is far from linear in
        # the size of a function.
        # The temporaries live in one Vec (slot = position) rather than in thousands of local variables: for number
        # types that own memory, a function with 15000 droppable locals takes the compiler tens of minutes.
        order = sorted(need); slot = {i: n for n, i in enumerate(order)}
        lines = []; nops = 0
        def rat(p, q): return f'F::int({p})' if q == 1 else f'F::ratio({p}, {q})'
        c = lambda j: f't[{slot[j]}].clone()'
        for i in order:
            nd = self.nodes[i]; k = nd[0]
            if k == 'var': rhs = varexpr(nd[1])
            elif k == 'const': rhs = rat(nd[1], nd[2])
            elif k == 'add': rhs = f'{c(nd[1])} + {c(nd[2])}'
            elif k == 'sub': rhs = f'{c(nd[1])} - {c(nd[2])}'
            elif k == 'neg': rhs = f'-{c(nd[1])}'
            elif k == 'mul': rhs = f'{c(nd[1])} * {c(nd[2])}'
            elif k == 'div': rhs = f'{c(nd[1])} / {c(nd[2])}'
            elif k == 'scale': rhs = f't[{slot[nd[1]]}].mul_ratio({nd[2]}, {nd[3]})'
            elif k == 'sqrt': rhs = f't[{slot[nd[1]]}].sqrt()'
            elif k == 'ln': rhs = f't[{slot[nd[1]]}].ln()'
            if k not in ('var', 'const'): nops += 1
            lines.append(f'    t.push({rhs});')
        self.size = len(order)
        self.slot = slot
        return lines, nops

CHUNK = 200
def chunked(name, sig_args, call_args, lines, size):
    """the statements `lines` as helper functions name_0, name_1, ... of CHUNK statements each, plus the calls"""
    helpers = []; calls = [f'    let mut t: Vec<F> = Vec::with_capacity({size});']
    for n in range(0, len(lines), CHUNK):
        fn = f'{name}_{n // CHUNK}'
        helpers.append(f'#[inline(never)]\nfn {fn}<F: Field>(t: &mut Vec<F>, {sig_args}) {{\n' + '\n'.join(lines[n:n + CHUNK]) + '\n}')
        calls.append(f'    {fn}(&mut t, {call_args});')
    return helpers, calls

def cse_to_graph(g, exprs, env):
    """sympy common-subexpression elimination, then conversion to the graph"""
    reps, red = sp.cse(exprs, optimizations=None, order='none')
    env = dict(env)
    for s, e in reps: env[s] = g.from_sympy(e, env)
    return [g.from_sympy(e, env) for e in red]

HEADER = '''// GENERATED by sims/three_body/gen_rust.py -- do not edit.
#![allow(clippy::all)]
#![allow(unused_variables)]
use crate::num_core::real::Field;
'''

# ------------------------------------------------------------------ N = 3 Lagrangian and gradients
def gen_lagrangian(path, N=3):
    t0 = time.time()
    ms = sp.symbols('m0:%d' % N, positive=True)
    X = [[sp.Function(f'x{a}{c}')(t) for c in 'xyz'] for a in range(N)]
    L0, L2, L4 = build(N, list(ms), X)
    ys = sp.symbols('y0:%d' % (3 * N), real=True); vs = sp.symbols('v0:%d' % (3 * N), real=True); as_ = sp.symbols('a0:%d' % (3 * N), real=True)
    rep = {}
    for a in range(N):
        for k in range(3):
            f = X[a][k]; i = 3 * a + k
            rep[sp.diff(f, t, 2)] = as_[i]; rep[sp.diff(f, t)] = vs[i]
    rep2 = {X[a][k]: ys[3 * a + k] for a in range(N) for k in range(3)}
    L2, L4 = [L.subs(rep).subs(rep2) for L in (L2, L4)]
    assert not L2.has(*as_), 'L2 must not depend on accelerations'
    print(f'  Lagrangian built: {time.time()-t0:.0f} s', flush=True)
    out = [HEADER]
    def varexpr(name):
        if name[0] in 'yva': return f'{name[0]}[{name[1:]}].clone()'
        if name[0] == 'm': return f'm[{name[1:]}].clone()'
        return 'g.clone()'
    for label, L, has_a in (('2', L2, False), ('4', L4, True)):
        g = Graph(); env = {s: g.var(str(s)) for s in list(ys) + list(vs) + list(as_) + list(ms)}; env[Gs] = g.var('G')
        (Ln,) = cse_to_graph(g, [L], env)
        nL = len(g.nodes)
        wrt = [env[s] for s in list(ys) + list(vs) + (list(as_) if has_a else [])]
        gr = g.grad(Ln, wrt)
        lines, nops = g.emit([Ln] + gr, varexpr)
        n = 3 * N
        args = 'y: &[F], v: &[F], a: &[F], m: &[F], g: &F' if has_a else 'y: &[F], v: &[F], m: &[F], g: &F'
        ret = '(F, Vec<F>, Vec<F>, Vec<F>)' if has_a else '(F, Vec<F>, Vec<F>)'
        doc = {'2': '1PN part L2 of the Lagrangian (coefficient of 1/c^2), N = 3: (L2, dL2/dy, dL2/dv)',
               '4': '2PN part L4 of the Lagrangian (coefficient of 1/c^4), N = 3: (L4, dL4/dy, dL4/dv, dL4/da)'}[label]
        helpers, calls = chunked(f'lagr{label}_part', args, 'y, v, a, m, g' if has_a else 'y, v, m, g', lines, g.size)
        out += helpers
        out.append(f'\n/// {doc}.\n/// {nops} operations (the value alone: {nL} graph nodes).\n#[inline(never)]\npub fn lagr{label}_n3<F: Field>({args}) -> {ret} {{')
        out += calls
        vec = lambda ids: 'vec![' + ', '.join(f't[{g.slot[i]}].clone()' for i in ids) + ']'
        parts = [f't[{g.slot[Ln]}].clone()', vec(gr[:n]), vec(gr[n:2 * n])] + ([vec(gr[2 * n:])] if has_a else [])
        out.append('    (' + ', '.join(parts) + ')\n}')
        print(f'  L{label}: {nops} operations with gradient, {time.time()-t0:.0f} s', flush=True)
    open(path, 'w').write('\n'.join(out) + '\n')

# ------------------------------------------------------------------ two-body terms of eq. (339), (340)
def gen_pair(path):
    spec = importlib.util.spec_from_file_location('lrr339_sym', os.path.join(HERE, '../two_body/lrr339.py'))
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    mod.np = types.SimpleNamespace(sqrt=sp.sqrt, log=sp.log, pi=sp.pi); mod.PI2 = sp.pi ** 2
    # the transcription uses floats such as 1.5; make them exact
    exact = lambda e: sp.nsimplify(sp.sympify(e), rational=True)
    y1 = sp.symbols('p0:3', real=True); y2 = sp.symbols('q0:3', real=True); v1 = sp.symbols('u0:3', real=True); v2 = sp.symbols('w0:3', real=True)
    m1, m2, G, rp0 = sp.symbols('m1 m2 G rp0', positive=True)
    arr = lambda z: np.array(list(z), dtype=object)
    A = [mod.acc1(arr(y1), arr(y2), arr(v1), arr(v2), m1, m2, G, sp.Integer(1), k, rp0) for k in range(4)]
    E = [mod._E_half(arr(y1), arr(y2), arr(v1), arr(v2), m1, m2, G, sp.Integer(1), k, rp0) for k in range(4)]
    out = [HEADER]
    def varexpr(name):
        tab = {'p': 'y1', 'q': 'y2', 'u': 'v1', 'w': 'v2'}
        if name[0] in tab and name[1:].isdigit(): return f'{tab[name[0]]}[{name[1:]}].clone()'
        return {'m1': 'm1.clone()', 'm2': 'm2.clone()', 'G': 'g.clone()', 'rp0': 'rp0.clone()', 'PI': 'F::pi()'}[name]
    for k in (1, 2, 3):
        g = Graph(); env = {s: g.var(str(s)) for s in list(y1) + list(y2) + list(v1) + list(v2) + [m1, m2, G, rp0]}
        acc = [exact(A[k][i] - A[k - 1][i]) for i in range(3)]; en = exact(E[k] - E[k - 1])
        nodes = cse_to_graph(g, acc + [en], env)
        lines, nops = g.emit(nodes, varexpr)
        sig = 'y1: &[F], y2: &[F], v1: &[F], v2: &[F], m1: &F, m2: &F, g: &F, rp0: &F'
        helpers, calls = chunked(f'pair{k}_part', sig, 'y1, y2, v1, v2, m1, m2, g, rp0', lines, g.size)
        out += helpers
        out.append(f'''
/// Two-body {k}PN terms (coefficients of 1/c^{2*k}) of Blanchet's Living Review eqs. (339), (340), harmonic coordinates:
/// acceleration of body 1 due to body 2, and body 1's half of the energy (the total is the sum of both halves).
/// rp0 is the gauge constant r'_0 of the 3PN logarithms.  {nops} operations.
#[inline(never)]
pub fn pair{k}<F: Field>({sig}) -> ([F; 3], F) {{''')
        out += calls
        sl = g.slot; out.append(f'    ([t[{sl[nodes[0]]}].clone(), t[{sl[nodes[1]]}].clone(), t[{sl[nodes[2]]}].clone()], t[{sl[nodes[3]]}].clone())\n}}')
        print(f'  pair {k}PN: {nops} operations', flush=True)
    open(path, 'w').write('\n'.join(out) + '\n')

if __name__ == '__main__':
    root = os.path.join(HERE, '../../pn')
    gen_pair(os.path.join(root, 'pair_gen.rs'))
    gen_lagrangian(os.path.join(root, 'lagr_gen.rs'))
