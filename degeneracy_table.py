#!/usr/bin/env python3
"""Numerical illustration for Section 5 (Table 2 and the slope at the degenerate locus).

NOT part of any proof. Requires mpmath. Works at 60 significant digits.

The six circle constructions depend only on the four ports p0, p4, p10, p14.  We keep
p0 = (0,0), p4 = (1,0), p14 at their values in the core root, and move p10 along the
ray from T = (1/2, sqrt(3)/2) through the root value of p10, so that
|p10 - T| = 1 + t*delta10, t in [0, 1].  At t = 0 the Lemma gives an exact but
degenerate closure.  For each t we rerun the construction with the signs of the best
completion and report the closing error and the three gaps.  (For t < 1 the moved
port is no longer part of an exact unit realization of the core; this is a statement
about the gadget construction as a function of its ports.)
"""
import json
from pathlib import Path

import mpmath as mp

mp.mp.dps = 60
HERE = Path(__file__).resolve().parent
cert = json.loads((HERE / 'K18_root45_rational_certificate.json').read_text())
D = cert['coordinate_denominator']
P = {int(k): (mp.mpf(v[0]) / D, mp.mpf(v[1]) / D) for k, v in cert['coordinates_numerators'].items()}
free = cert['free_vertex_order']
eqs = [tuple(e) for e in cert['edge_order_for_equations']]

# Newton-polish the rational centre to 60 digits (the certified root lies within 1e-10 of it).
for _ in range(8):
    f = [(P[a][0] - P[b][0]) ** 2 + (P[a][1] - P[b][1]) ** 2 - 1 for a, b in eqs]
    J = mp.matrix(32, 32)
    for r, (a, b) in enumerate(eqs):
        for v, s in ((a, 1), (b, -1)):
            if v in free:
                i = free.index(v)
                J[r, 2 * i] += 2 * s * (P[a][0] - P[b][0])
                J[r, 2 * i + 1] += 2 * s * (P[a][1] - P[b][1])
    dx = mp.lu_solve(J, mp.matrix(f))
    for i, v in enumerate(free):
        P[v] = (P[v][0] - dx[2 * i], P[v][1] - dx[2 * i + 1])
res = max(abs((P[a][0] - P[b][0]) ** 2 + (P[a][1] - P[b][1]) ** 2 - 1) for a, b in eqs)
assert res < mp.mpf('1e-50')

OUTER = ((16, 0, 10), (18, 4, 14), (20, 0, 14), (21, 4, 10))
INNER = ((17, 16, 18), (19, 20, 21))
BEST = (1, -1, 1, -1, 1, 1)


def circle(p, q, s):
    ux, uy = q[0] - p[0], q[1] - p[1]
    ss = ux * ux + uy * uy
    assert 0 < ss < 4
    w = mp.sqrt((4 - ss) / ss) / 2
    return ((p[0] + q[0]) / 2 - s * w * uy, (p[1] + q[1]) / 2 + s * w * ux)


def dist(p, q):
    return mp.sqrt((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2)


def gadget(ports):
    Q = dict(ports)
    for (v, a, b), s in zip(OUTER + INNER, BEST):
        Q[v] = circle(Q[a], Q[b], s)
    return Q


T = (mp.mpf(1) / 2, mp.sqrt(3) / 2)
r0 = dist(P[10], T)
delta = r0 - 1
u = ((P[10][0] - T[0]) / r0, (P[10][1] - T[1]) / r0)


def at(t):
    Q = dict(P)
    rad = 1 + t * delta
    Q[10] = (T[0] + u[0] * rad, T[1] + u[1] * rad)
    G = gadget(Q)
    return (dist(G[17], G[19]) - 1, dist(G[16], G[21]), dist(G[17], G[4]), dist(G[19], G[0]))


print('delta10 =', mp.nstr(delta, 15))
rows = []
for t in ['1', '0.5', '0.1', '0.01', '0.001', '0']:
    eps, g1, g2, g3 = at(mp.mpf(t))
    ratio = eps / (-mp.mpf(t) * delta) if t != '0' else None
    rows.append((t, eps, g1, g2, g3, ratio))
    print('t=%-6s eps=%s  |16-21|=%s  |17-4|=%s  |19-0|=%s  eps/|t delta|=%s' % (
        t, mp.nstr(eps, 6), mp.nstr(g1, 5), mp.nstr(g2, 5), mp.nstr(g3, 5),
        mp.nstr(ratio, 6) if ratio is not None else '-'))
h = mp.mpf('1e-25')
slope = (at(h / delta)[0] - at(-h / delta)[0]) / (2 * h)  # d eps / d(delta10) at the locus
print('d eps / d delta10 at the degenerate locus =', mp.nstr(slope, 8))
(HERE / 'degeneracy_table.json').write_text(json.dumps({
    'delta10': str(delta),
    'rows': [{'t': t, 'eps': str(e), 'gap_16_21': str(a), 'gap_17_4': str(b), 'gap_19_0': str(c),
              'eps_over_abs_tdelta': (str(r) if r is not None else None)} for t, e, a, b, c, r in rows],
    'slope_at_locus': str(slope)}, indent=1))
