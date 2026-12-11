"""Writes the explicit three-body accelerations (Newton, 1PN, 2PN; all three bodies, nothing abbreviated) as Markdown
with LaTeX formulas, from the FORM result acc3_F.out (body 1; bodies 2 and 3 by relabelling the indices).
  python3 acc3_tex.py > ../../pn2_acceleration_3body.md          (units with G = 1; the default)
  python3 acc3_tex.py --with-G > file.md                           (the factors G^n written out)
Notation used in the output: r_ab = |x_a - x_b|, n_ab = (x_a - x_b)/r_ab, v_a, m_a, c (and G with --with-G).  Nothing else."""
import sys, os
from fractions import Fraction as Fr
from collections import defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from acc3_check import parse

WITH_G = '--with-G' in sys.argv

VEC_ORDER = ['n12', 'n13', 'v1', 'v2', 'v3']

def structure(terms, order):
    """{(mass powers (m1, m2, m3), vector): [(coef, r-powers {pair: p}, S power, dots {(a, b): p})]}"""
    blocks = defaultdict(list)
    for c, f in terms:
        if f.get('ep', 0) != order: continue
        mp = (f.get('m1', 0), f.get('m2', 0), f.get('m3', 0))
        rp = {'12': f.get('r12', 0), '13': f.get('r13', 0), '23': f.get('r23', 0)}
        sp = f.get('S', 0); dots = {}; vec = None
        for k, p in f.items():
            if '.' not in k: continue
            a, b = k.split('.')
            if 'DV' in (a, b):
                o = b if a == 'DV' else a
                if o.startswith('y'): rp[o[1:]] += 1; vec = 'n' + o[1:]
                else: vec = o
                continue
            for q in (a, b):
                if q.startswith('y'): rp[q[1:]] += p
            a2 = 'n' + a[1:] if a.startswith('y') else a; b2 = 'n' + b[1:] if b.startswith('y') else b
            key = tuple(sorted((a2, b2), key=lambda z: (z[0] != 'n', z)))
            dots[key] = dots.get(key, 0) + p
        blocks[(mp, vec)].append((c, rp, sp, dots))
    return blocks

def relabel(name, perm):
    """n12 -> n_{perm(1) perm(2)},  v1 -> v_{perm(1)}"""
    return name[0] + ''.join(str(perm[int(ch)]) for ch in name[1:])
def tex_vec(name, perm):
    n = relabel(name, perm)
    return r'\boldsymbol{%s}_{%s}' % (n[0], n[1:])
def tex_r(pair, perm):
    a, b = sorted((perm[int(pair[0])], perm[int(pair[1])]))
    return 'r_{%d%d}' % (a, b)
def powtex(base, p):
    return base if p == 1 else '%s^{%d}' % (base, p)
def tex_term(term, perm, first):
    c, rp, sp, dots = term
    num = []; den = []
    for (a, b), p in sorted(dots.items()):
        if a == b:                                     # v_a . v_a = v_a^2
            ra = relabel(a, perm); num.append('v_{%s}^{%d}' % (ra[1:], 2 * p))
        else:
            num.append(powtex(r'(%s\!\cdot\!%s)' % (tex_vec(a, perm), tex_vec(b, perm)), p))
    for pair in ('12', '13', '23'):
        p = rp[pair]
        if p > 0: num.append(powtex(tex_r(pair, perm), p))
        elif p < 0: den.append(powtex(tex_r(pair, perm), -p))
    if sp < 0:
        ssum = '(%s+%s+%s)' % tuple(sorted(tex_r(q, perm) for q in ('12', '13', '23')))
        den.append(powtex(ssum, -sp))
    assert sp <= 0
    cn, cd = abs(c.numerator), c.denominator
    sign = '-' if c < 0 else ('' if first else '+')
    ns = r'\,'.join(([str(cn)] if cn != 1 or not num else []) + num)
    ds = r'\,'.join(([str(cd)] if cd != 1 else []) + den)
    return sign + (r'\frac{%s}{%s}' % (ns, ds) if ds else ns)

def mass_tex(mp, perm):
    out = []
    for i, p in enumerate(mp):
        if p: out.append(powtex('m_{%d}' % perm[i + 1], p))
    g = sum(mp)
    return (powtex('G', g) + r'\,' if g and WITH_G else '') + r'\,'.join(out)

def write_order(terms, order, perm, per_line=3):
    blocks = structure(terms, order)
    keys = sorted(blocks, key=lambda k: (sum(k[0]), VEC_ORDER.index(k[1]), tuple(-x for x in k[0])))
    nterm = 0
    for bi, key in enumerate(keys):
        mp, vec = key
        ts = sorted(blocks[key], key=lambda t: (t[2], sorted(t[1].items()), sorted(t[3].items()), t[0]))
        nterm += len(ts)
        lines = []
        for i in range(0, len(ts), per_line):
            lines.append(' '.join(tex_term(t, perm, first=(i == 0 and q == 0)) for q, t in enumerate(ts[i:i + per_line])))
        body = (r'\\' + '\n&').join(lines)
        print('$$\n\\begin{aligned}\n%s%s\\,\\Big[\\,&%s\\,\\Big]\\,%s\n\\end{aligned}\n$$\n' % ('' if bi == 0 else '+\\;', mass_tex(mp, perm), body, tex_vec(vec, perm)))
    return len(keys), nterm

if __name__ == '__main__':
    terms = parse()
    PERMS = {1: {1: 1, 2: 2, 3: 3}, 2: {1: 2, 2: 3, 3: 1}, 3: {1: 3, 2: 1, 3: 2}}
    counts = {o: sum(len(v) for v in structure(terms, o).values()) for o in (0, 2, 4)}
    print('# 3 体の加速度：ニュートン，1PN，2PN（略さない式）\n')
    print('調和ゲージの 2PN ラグランジアン（[`fokker_2pn.md`](fokker_2pn.md) の式 (5.1)–(6.3)）から，一般化された Euler–Lagrange 方程式と'
          'オーダー縮約で導いた 3 体の加速度を，省略記号を使わずに書く．\n')
    print('$$\\boldsymbol a_a=\\boldsymbol a_a^{\\rm N}+\\frac{1}{c^{2}}\\,\\boldsymbol a_a^{(1)}+\\frac{1}{c^{4}}\\,\\boldsymbol a_a^{(2)}\\qquad(a=1,2,3)$$\n')
    print('使う記号は次のものだけである．\n')
    if WITH_G:
        print('- $\\boldsymbol x_a$，$\\boldsymbol v_a$，$m_a$：天体 $a$ の位置，速度，質量．$G$：重力定数．$c$：光速．')
    else:
        print('- 単位：重力定数を $G=1$ とする（無次元化）．$G$ を戻すには，各ブロックの質量の積 $m\\cdots m$（$k$ 個の積）に $G^{k}$ を掛ける．')
        print('- $\\boldsymbol x_a$，$\\boldsymbol v_a$，$m_a$：天体 $a$ の位置，速度，質量．$c$：光速（速さの単位 $\\sqrt{GM/L}$ で測った値．$M$，$L$ は質量と長さの単位）．')
    print('- $r_{ab}=|\\boldsymbol x_a-\\boldsymbol x_b|$，$\\boldsymbol n_{ab}=(\\boldsymbol x_a-\\boldsymbol x_b)/r_{ab}$（$\\boldsymbol n_{ba}=-\\boldsymbol n_{ab}$）．'
          '$v_a^{2}=\\boldsymbol v_a\\!\\cdot\\!\\boldsymbol v_a$，$v_a^{4}=(v_a^{2})^{2}$．\n')
    print('各次数の加速度は，下に並べた式（ブロック）の**総和**である．1 つのブロックは「質量の積 × [ 係数 ] × ベクトル」の形で，'
          '係数は角括弧の中の項の和である．ブロックへの分け方は項を並べる順序だけの問題で，式の省略や置き換えはしていない．\n')
    print('項の数（天体 1 つあたり）：ニュートン %d 項，1PN %d 項，2PN %d 項．\n' % (counts[0], counts[2], counts[4]))
    print('導出：[`pn2_scripts/acc3/gen_acc3.py`](pn2_scripts/acc3/gen_acc3.py) が作る FORM のプログラム（有理数の厳密な計算）．'
          '検査：[`pn2_scripts/acc3/acc3_check.py`](pn2_scripts/acc3/acc3_check.py)（[`../sims/three_body/pn3.py`](../sims/three_body/pn3.py) の加速度との数値比較）．'
          '天体 2，3 の式は，天体 1 の式で添字を $1\\to2\\to3\\to1$ と順に入れ替えたものである．\n')
    print('注意：2PN の' + (' $G^{3}$ の項' if WITH_G else '質量の 3 次の項（$G^{3}$ に当たる項）') + 'のうち 3 体が同時に関わる静的な部分は，数値積分への当てはめで同定した式（`fokker_2pn.md` 式 (6.3)）に基づく．\n')
    names = {0: ('ニュートン', '\\boldsymbol a_%d^{\\rm N}'), 2: ('1PN', '\\boldsymbol a_%d^{(1)}'), 4: ('2PN', '\\boldsymbol a_%d^{(2)}')}
    for body in (1, 2, 3):
        print('## 天体 %d\n' % body)
        for o in (0, 2, 4):
            nm, sym = names[o]
            print('### %s：$%s$\n' % (nm, sym % body))
            print('$%s$ は次のブロックの和：\n' % (sym % body))
            write_order(terms, o, PERMS[body])
