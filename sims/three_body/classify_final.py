"""Classification of the states at t = 100 of the runs in which no body has escaped (final_states.sh output).
   python3 classify_final.py IN.out > IN.cls
The pair with the most negative two-body energy is taken as the inner binary, the third body as the tertiary, and
the tertiary's motion relative to the binary's centre of mass is treated as a Kepler problem (binary as one body).
Columns of the output:
  x y class  R/r_in  eps_tide  E_in E_out  a_in e_in  a_out e_out q_out Q_out  Y Y_MA  t_ret  tertiary  2T/|V|  I  dI/dt
class: 1 = interacting (R < 3 r_in: no hierarchy), 2 = hierarchical and outer orbit unbound (escape under way, not yet
detected), 3 = excursion (outer orbit bound, unstable by the Mardling-Aarseth criterion; the tertiary returns at
t_ret = time of the next outer pericentre), 4 = stable hierarchical triple (outer orbit bound, Y >= Y_MA).
eps_tide = (m_k / m_in) (r_in / R)^3; Y = q_out / a_in; Y_MA = 2.8 (1 + m_k/m_in)^(2/5) (1 + e_out)^(2/5) (1 - e_out)^(-1/6)."""
import sys, math
m = [3.0, 4.0, 5.0]
for line in open(sys.argv[1]):
    w = line.split()
    if len(w) != 22: continue
    x0, y0, t = float(w[0]), float(w[1]), float(w[2])
    s = [float(c) for c in w[4:22]]
    P = [s[3 * i:3 * i + 3] for i in range(3)]; V = [s[9 + 3 * i:12 + 3 * i] for i in range(3)]
    M = sum(m)
    cp = [sum(m[i] * P[i][c] for i in range(3)) / M for c in range(3)]
    cv = [sum(m[i] * V[i][c] for i in range(3)) / M for c in range(3)]
    P = [[P[i][c] - cp[c] for c in range(3)] for i in range(3)]; V = [[V[i][c] - cv[c] for c in range(3)] for i in range(3)]
    dot = lambda a, b: sum(a[c] * b[c] for c in range(3))
    sub = lambda a, b: [a[c] - b[c] for c in range(3)]
    T = 0.5 * sum(m[i] * dot(V[i], V[i]) for i in range(3))
    pairs = [(0, 1), (0, 2), (1, 2)]
    Vpot = -sum(m[i] * m[j] / math.sqrt(dot(sub(P[i], P[j]), sub(P[i], P[j]))) for i, j in pairs)
    I = sum(m[i] * dot(P[i], P[i]) for i in range(3)); dI = 2 * sum(m[i] * dot(P[i], V[i]) for i in range(3))
    best = None
    for i, j in pairs:
        d = sub(P[i], P[j]); u = sub(V[i], V[j]); r = math.sqrt(dot(d, d)); mu = m[i] * m[j] / (m[i] + m[j])
        E = mu * (0.5 * dot(u, u) - (m[i] + m[j]) / r)
        if best is None or E < best[0]: best = (E, i, j, d, u, r)
    E_in, i, j, d, u, r_in = best
    k = 3 - i - j; mb = m[i] + m[j]
    a_in = -m[i] * m[j] / (2 * E_in) if E_in < 0 else float('inf')
    h_in = d[0] * u[1] - d[1] * u[0]
    e_in = math.sqrt(max(0.0, 1 + 2 * (0.5 * dot(u, u) - mb / r_in) * h_in ** 2 / mb ** 2))
    cb = [(m[i] * P[i][c] + m[j] * P[j][c]) / mb for c in range(3)]; vb = [(m[i] * V[i][c] + m[j] * V[j][c]) / mb for c in range(3)]
    Rv = sub(P[k], cb); Uv = sub(V[k], vb); R = math.sqrt(dot(Rv, Rv)); muo = mb * m[k] / M
    eps_spec = 0.5 * dot(Uv, Uv) - M / R; E_out = muo * eps_spec
    h = Rv[0] * Uv[1] - Rv[1] * Uv[0]
    e_out = math.sqrt(max(0.0, 1 + 2 * eps_spec * h * h / M ** 2))
    rdot = dot(Rv, Uv) / R
    tide = m[k] / mb * (r_in / R) ** 3
    if eps_spec < 0:
        a_out = -M / (2 * eps_spec); q_out = a_out * (1 - e_out); Q_out = a_out * (1 + e_out)
        n = math.sqrt(M / a_out ** 3)
        cosE = (1 - R / a_out) / e_out if e_out > 0 else 1.0
        Ea = math.acos(max(-1.0, min(1.0, cosE)))
        if rdot < 0: Ea = 2 * math.pi - Ea
        Mn = Ea - e_out * math.sin(Ea)
        t_ret = t + (2 * math.pi - Mn) / n
        Y = q_out / a_in; q = m[k] / mb
        YMA = 2.8 * (1 + q) ** 0.4 * (1 + e_out) ** 0.4 * (1 - e_out) ** (-1 / 6)
    else:
        a_out = M / (2 * eps_spec); q_out = a_out * (e_out - 1); Q_out = float('inf'); t_ret = float('inf'); Y = q_out / a_in; YMA = 0.0
    if R < 3 * r_in: cls = 1
    elif eps_spec >= 0: cls = 2
    elif Y < YMA: cls = 3
    else: cls = 4
    print(f"{x0:.10f} {y0:.10f} {cls} {R / r_in:.4f} {tide:.3e} {E_in:.6f} {E_out:.6f} {a_in:.6f} {e_in:.5f} {a_out:.5f} {e_out:.5f} "
          f"{q_out:.5f} {Q_out:.5f} {Y:.4f} {YMA:.4f} {t_ret:.3f} {m[k]:.0f} {2 * T / -Vpot:.4f} {I:.4f} {dI:.4f}")
