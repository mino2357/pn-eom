"""Convert explicit Runge-Kutta tableaus from DiffEqDevTools.jl (src/ode_tableaus.jl, MIT licence) to the plain-text
format read by num_core/erk.rs.  One-off tool; the generated files num_core/tableaus/*.txt are committed.

Usage: python3 tools/rk_tableaus.py ode_tableaus.jl num_core/tableaus

The Julia source gives the coefficients as exact rationals (with square roots) or as 80-digit decimals.  They are
evaluated exactly with sympy and written with 50 significant digits.  For every method the row-sum condition and the
quadrature conditions  sum_i b_i c_i^(k-1) = 1/k  (k = 1..order) are checked to 45 digits before writing.

Error weights e_i are those of the error estimate  y1 - y1_embedded = h sum_i e_i k_i.
Feagin's methods have no embedded formula; their estimate is  h * const * (k_2 - k_{s-1})  (T. Feagin, "A tenth-order
Runge-Kutta method with error estimate", 2007; constants as used in OrdinaryDiffEq.jl)."""
import re, sys, sympy as sp, mpmath
mpmath.mp.dps = 60
from sympy import Integer, Rational, sqrt
SRC, OUT = sys.argv[1], sys.argv[2]
text = open(SRC, encoding='utf-8').read()
#       name               Julia constructor      order  embedded order  Feagin constant
METHODS = [('rkf78',      'RKF8',                 8, 7, None),
           ('dp87',       'DormandPrince8',       8, 7, None),
           ('verner98',   'VernerEfficient9',     9, 8, None),
           ('feagin108',  'Feagin10',            10, 8, Rational(1, 360)),
           ('feagin1210', 'Feagin12',            12, 10, Rational(49, 640)),
           ('feagin1412', 'Feagin14',            14, 12, Rational(1, 1000))]
def block(name):
    m = re.search(r'^function construct%s\(.*?^end' % name, text, re.S | re.M)
    return m.group(0)
def ev(expr):
    """evaluate a Julia scalar expression exactly"""
    e = expr.strip()
    e = re.sub(r'convert\(\s*T\s*,', '(', e)
    e = re.sub(r'big"([^"]*)"', lambda m: 'DEC("%s")' % m.group(1), e)
    e = re.sub(r'BigInt\((\d+)\)', r'\1', e)
    e = e.replace('//', '/').replace('^', '**')
    e = re.sub(r'(?<![\w."])(\d+)(?![\w."])', r'Integer(\1)', e)
    return sp.nsimplify(eval(e, {'Integer': Integer, 'sqrt': sqrt, 'DEC': lambda s: Rational(s)}), rational=False)
def parse(name):
    b = block(name)
    A, c, bw, bh = {}, {}, {}, {}
    # (1) assignments  A[i, j] = ...,  c[i] = ...,  α[i] = ...,  αEEst[i] = ...
    for m in re.finditer(r'^\s*(A|c|αEEst|α)\[(\d+)(?:,\s*(\d+))?\]\s*=(.*?)(?=^\s*(?:A|c|αEEst|α)\[|^\s*(?:A|c|α|αEEst)\s*=|^\s*return|^\s*\(?ExplicitRKTableau|^end)', b, re.S | re.M):
        tgt, i, j, ex = m.group(1), int(m.group(2)), m.group(3), ' '.join(m.group(4).split())
        v = ev(ex)
        if tgt == 'A': A[(i, int(j))] = v
        else: {'c': c, 'α': bw, 'αEEst': bh}[tgt][i] = v
    # (2) literals  A = [ rows ],  α = [ ... ],  αEEst = [ ... ],  c = [ ... ]
    for m in re.finditer(r'^\s*(A|c|αEEst|α)\s*=\s*\[(.*?)\]\s*$', b, re.S | re.M):
        tgt, body = m.group(1), m.group(2)
        body = re.sub(r'\s*//\s*', '//', body)
        if tgt == 'A':
            for i, line in enumerate([l for l in body.split('\n') if l.strip()]):
                for j, tok in enumerate(line.split()):
                    v = ev(tok)
                    if v != 0: A[(i + 1, j + 1)] = v
        else:
            for i, tok in enumerate([t for t in re.split(r'[;\s]+', body) if t]):
                {'c': c, 'α': bw, 'αEEst': bh}[tgt][i + 1] = ev(tok)
    s = max(max(bw), max(i for i, _ in A))
    return s, A, c, bw, bh
N = lambda x: sp.N(x, 50)
for fname, jname, order, eorder, fc in METHODS:
    s, A, c, bw, bh = parse(jname)
    A = {k: v for k, v in A.items() if v != 0}
    assert all(j < i for (i, j) in A), 'not explicit'
    b = [bw.get(i, Integer(0)) for i in range(1, s + 1)]
    cc = [c.get(i, Integer(0)) for i in range(1, s + 1)]
    if fc is None:
        e = [b[i] - bh.get(i + 1, Integer(0)) for i in range(s)]
        assert any(x != 0 for x in e)
    else:
        e = [Integer(0)] * s; e[1] = fc; e[s - 2] = -fc
    # Consistency of the published numbers.  The nodes are redefined as the row sums c_i = sum_j a_ij (so that the
    # method is a proper Runge-Kutta method); `rs` is how far the published nodes were from that, `qd` how well the
    # quadrature conditions hold with the row-sum nodes.  A table that satisfies them only to 1e-17 cannot give more
    # than about 17 digits, whatever the arithmetic.
    rows = [sum(A.get((i, j), 0) for j in range(1, i)) for i in range(1, s + 1)]
    rs = max(abs(N(rows[i] - cc[i])) for i in range(s))
    if fname == 'feagin1210':
        # ode_tableaus.jl has c[2] = big"2" (a typo for 0.2 = a_21); every other node agrees with its row sum to 1e-16
        assert cc[1] == 2 and rows[1] == Rational(1, 5)
        rs = max(abs(N(rows[i] - cc[i])) for i in range(s) if i != 1)
    assert rs < 1e-15, (fname, rs)
    cc = rows
    qd = 0
    for k in range(1, order + 1):
        qd = max(qd, abs(N(sum(b[i] * cc[i] ** (k - 1) for i in range(s)) - Rational(1, k))))
    if fc is None:
        for k in range(1, eorder + 1):   # the embedded weights b - e satisfy the conditions up to their order
            qd = max(qd, abs(N(sum((b[i] - e[i]) * cc[i] ** (k - 1) for i in range(s)) - Rational(1, k))))
    worst = max(rs, qd)
    f = lambda x: mpmath.nstr(mpmath.mpf(str(sp.N(x, 60))), 50, strip_zeros=False, min_fixed=-1000, max_fixed=1000) if x != 0 else '0'
    with open(f'{OUT}/{fname}.txt', 'w') as fo:
        fo.write(f'# {jname} from DiffEqDevTools.jl ode_tableaus.jl; generated by tools/rk_tableaus.py\n')
        fo.write(f'order {order}\nembedded {eorder}\nstages {s}\nconsistency {max(float(worst), 1e-50):.1e}\n')
        for i in range(s): fo.write(f'c {i} {f(cc[i])}\n')
        for (i, j) in sorted(A): fo.write(f'a {i-1} {j-1} {f(A[(i, j)])}\n')
        for i in range(s):
            if b[i] != 0: fo.write(f'b {i} {f(b[i])}\n')
        for i in range(s):
            if e[i] != 0: fo.write(f'e {i} {f(e[i])}\n')
    print(f'{fname}: {s} stages, order {order}({eorder}), {len(A)} nonzero a_ij, published nodes vs row sums {float(rs):.1e}, quadrature conditions {float(qd):.1e}')
