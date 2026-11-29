#!/usr/bin/env python3
"""Figures 1 and 3 of the note (Figure 2 is drawn by gentikz.py) (matplotlib + mpmath). Not part of any proof.

Coordinates: the rational centre of the core certificate, Newton-polished to 60 digits,
and the six circle constructions with the signs of each completion.  At the scales
drawn here this is indistinguishable from the certified configuration.
"""
import itertools
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
for f in ('lmroman10-regular.otf', 'lmroman10-italic.otf', 'lmroman10-bold.otf'):
    for root in ('/usr/share/texmf/fonts/opentype/public/lm/', '/usr/share/texlive/texmf-dist/fonts/opentype/public/lm/'):
        try:
            font_manager.fontManager.addfont(root + f)
            break
        except Exception:
            pass
_names = {font_manager.FontProperties(fname=f.fname).get_name() for f in font_manager.fontManager.ttflist if 'lmroman10-regular' in f.fname}
plt.rcParams.update({'font.family': 'serif', 'font.serif': sorted(_names) + ['DejaVu Serif'], 'mathtext.fontset': 'cm',
                     'font.size': 8, 'pdf.fonttype': 3, 'axes.linewidth': 0.6})
INK = '#1b2433'; GRAY = '#9aa5b1'; BLUE = '#2f5f93'; RED = '#c0392b'; MUTED = '#5d6875'; GRID = '#e6e9ed'
AMBER = '#c98a12'; TEAL = '#1f8a83'; PURPLE = '#6b4fb5'

mp.mp.dps = 60
cert = json.loads((HERE / 'K18_root45_rational_certificate.json').read_text())
D = cert['coordinate_denominator']
P = {int(k): (mp.mpf(v[0]) / D, mp.mpf(v[1]) / D) for k, v in cert['coordinates_numerators'].items()}
free = cert['free_vertex_order']; eqs = [tuple(e) for e in cert['edge_order_for_equations']]
for _ in range(8):
    f = [(P[a][0] - P[b][0]) ** 2 + (P[a][1] - P[b][1]) ** 2 - 1 for a, b in eqs]
    J = mp.matrix(32, 32)
    for r, (a, b) in enumerate(eqs):
        for v, s in ((a, 1), (b, -1)):
            if v in free:
                i = free.index(v)
                J[r, 2 * i] += 2 * s * (P[a][0] - P[b][0]); J[r, 2 * i + 1] += 2 * s * (P[a][1] - P[b][1])
    dx = mp.lu_solve(J, mp.matrix(f))
    for i, v in enumerate(free):
        P[v] = (P[v][0] - dx[2 * i], P[v][1] - dx[2 * i + 1])
OUTER = ((16, 0, 10), (18, 4, 14), (20, 0, 14), (21, 4, 10)); INNER = ((17, 16, 18), (19, 20, 21))
BEST = (1, -1, 1, -1, 1, 1)


def circle(p, q, s):
    ux, uy = q[0] - p[0], q[1] - p[1]; ss = ux * ux + uy * uy
    if ss >= 4:
        return None
    w = mp.sqrt((4 - ss) / ss) / 2
    return ((p[0] + q[0]) / 2 - s * w * uy, (p[1] + q[1]) / 2 + s * w * ux)


def complete(signs):
    Q = dict(P)
    for (v, a, b), s in zip(OUTER + INNER, signs):
        x = circle(Q[a], Q[b], s)
        if x is None:
            return None
        Q[v] = x
    return Q


dist = lambda p, q: mp.sqrt((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2)
Q = complete(BEST)
X = {v: np.array([float(c[0]), float(c[1])]) for v, c in Q.items()}
E = [tuple(e) for e in json.loads((HERE / 'source_numeric_coordinates.json').read_text())['edges']]
CORE = set(range(16)) | {24, 25}
T = np.array([0.5, np.sqrt(3) / 2])

# ---------------------------------------------------------------- Figure 1
fig = plt.figure(figsize=(6.0, 3.55))
a = fig.add_axes([0.0, 0.02, 0.56, 0.96]); a.set_aspect('equal'); a.axis('off')
for u, v in E:
    if (u, v) == (17, 19):
        continue
    g = u in CORE and v in CORE
    a.plot(*zip(X[u], X[v]), color=GRAY if g else BLUE, lw=0.55 if g else 0.95, alpha=0.9, zorder=2, solid_capstyle='round')
a.plot(*zip(X[17], X[19]), color=RED, lw=1.8, zorder=4, solid_capstyle='round')
th = np.linspace(0, 2 * np.pi, 400)
a.plot(T[0] + np.cos(th), T[1] + np.sin(th), color=AMBER, lw=0.6, ls=(0, (3, 2)), alpha=0.8, zorder=1)
a.plot(*T, marker='x', color=AMBER, ms=5, mew=1.0, zorder=6)
for v, c in X.items():
    col = RED if v in (17, 19) else (BLUE if v not in CORE else INK)
    a.plot(*c, 'o', ms=3.0 if v in CORE else 3.6, color=col, mec='white', mew=0.5, zorder=5)
lab = {0: (-9, 4), 19: (-9, -9), 4: (5, 4), 17: (5, -9), 10: (-11, -8), 25: (5, -8), 16: (6, -1), 21: (6, -1),
       8: (-3, 5), 20: (5, -3), 24: (5, -4), 13: (-12, 1), 18: (-11, -6), 9: (5, -6), 11: (-11, -4), 3: (5, -3),
       7: (-10, 2), 5: (-8, 4), 12: (-11, -6), 2: (-8, -7), 1: (-8, -7), 6: (-8, -6), 14: (5, -5), 15: (5, -6)}
for v, c in X.items():
    col = RED if v in (17, 19) else (BLUE if v not in CORE else INK)
    ox, oy = lab.get(v, (4, 4))
    if v == 21:
        continue
    txt = '16, 21' if v == 16 else str(v)
    a.annotate(txt, c, xytext=(ox, oy), textcoords='offset points', fontsize=6.6, color=col, zorder=7)
a.annotate('$T$', T, xytext=(-3, 6), textcoords='offset points', fontsize=8, color=AMBER, ha='center')
for p in ((16, 21), (17, 4), (19, 0)):
    m = (X[p[0]] + X[p[1]]) / 2
    a.add_patch(plt.Circle(m, 0.045, fill=False, ec=MUTED, lw=0.5, ls=(0, (1, 1.2)), zorder=3))
a.set_xlim(-0.62, 1.55); a.set_ylim(-1.12, 1.90)
a.text(-0.60, 1.83, '(a)', fontsize=9, color=INK)

# (b) near-concurrence at T of the unit circles around p0, p4, p10
b = fig.add_axes([0.60, 0.53, 0.38, 0.44]); b.set_aspect('equal')
R = 0.0105
cen = T + np.array([0.001, 0.0005])
for ctr, col, nm in ((X[0], INK, '0'), (X[4], INK, '4'), (X[10], TEAL, '10')):
    ang0 = np.arctan2(*(cen - ctr)[::-1])
    tt = np.linspace(ang0 - 0.03, ang0 + 0.03, 300)
    b.plot(ctr[0] + np.cos(tt), ctr[1] + np.sin(tt), color=col, lw=0.9 if nm == '10' else 0.7,
           ls='-' if nm != '10' else (0, (4, 1.5)))
for v, col in ((16, BLUE), (21, BLUE)):
    b.plot(*X[v], 'o', ms=3.6, color=col, mec='white', mew=0.5, zorder=5)
b.plot(*T, marker='x', color=AMBER, ms=5, mew=1.0, zorder=6)
b.annotate('$T$', T, xytext=(-3, -12), textcoords='offset points', fontsize=8, color=AMBER)
b.annotate('16', X[16], xytext=(-12, 3), textcoords='offset points', fontsize=7, color=BLUE)
b.annotate('21', X[21], xytext=(-12, 4), textcoords='offset points', fontsize=7, color=BLUE)
b.set_xlim(cen[0] - R, cen[0] + R); b.set_ylim(cen[1] - R * 0.62, cen[1] + R * 0.62)
b.set_xticks([]); b.set_yticks([])
for s in b.spines.values():
    s.set_color(GRID)
b.plot([cen[0] + R * 0.45, cen[0] + R * 0.45 + 0.005], [cen[1] + R * 0.5] * 2, color=INK, lw=1.0)
b.text(cen[0] + R * 0.45 + 0.0025, cen[1] + R * 0.53, r'$5\cdot10^{-3}$', fontsize=6.4, ha='center', va='bottom')
b.text(0.02, 1.03, r'(b) near $T$: $|p_{10}-T|\approx 1-0.0023$', transform=b.transAxes, fontsize=8, color=INK)

# (c) closing gap at p17
c = fig.add_axes([0.60, 0.04, 0.38, 0.40]); c.set_aspect('equal')
R2 = 2.6e-4
cen2 = X[17]
for ctr, col, ls in ((X[16], BLUE, '-'), (X[18], BLUE, '-'), (X[19], RED, (0, (4, 1.5)))):
    ang0 = np.arctan2(*(cen2 - ctr)[::-1])
    tt = np.linspace(ang0 - 6e-4, ang0 + 6e-4, 200)
    c.plot(ctr[0] + np.cos(tt), ctr[1] + np.sin(tt), color=col, lw=0.9, ls=ls)
c.plot(*X[17], 'o', ms=4, color=RED, mec='white', mew=0.5, zorder=5)
c.annotate('17', X[17], xytext=(4, 3), textcoords='offset points', fontsize=7, color=RED)
c.set_xlim(cen2[0] - R2, cen2[0] + R2); c.set_ylim(cen2[1] - R2 * 0.66, cen2[1] + R2 * 0.66)
c.set_xticks([]); c.set_yticks([])
for s in c.spines.values():
    s.set_color(GRID)
c.plot([cen2[0] - 5e-5, cen2[0] + 5e-5], [cen2[1] + R2 * 0.5] * 2, color=INK, lw=1.0)
c.text(cen2[0], cen2[1] + R2 * 0.53, r'$10^{-4}$', fontsize=6.4, ha='center', va='bottom')
c.text(0.02, 1.03, r'(c) near $p_{17}$: gap $1.52\cdot10^{-4}$', transform=c.transAxes, fontsize=8, color=INK)
fig.savefig(HERE / 'fig_configuration.pdf', bbox_inches='tight', pad_inches=0.02)
fig.savefig(HERE / 'fig_configuration.png', dpi=220, bbox_inches='tight', pad_inches=0.02)

# ---------------------------------------------------------------- Figure 3
rows = []
for sg in itertools.product((1, -1), repeat=6):
    R_ = complete(sg)
    if R_ is None:
        continue
    eps = abs(dist(R_[17], R_[19]) - 1)
    A = dist(R_[16], R_[21]) < 0.01; B = dist(R_[18], R_[20]) < 0.05
    rows.append((float(eps), A, B, sg))
rows.sort()
assert len(rows) == 48
fig, ax = plt.subplots(figsize=(6.0, 2.2))
cls = {(True, False): (AMBER, 'inherits A ($p_{16}\\approx p_{21}$)'), (False, True): (TEAL, 'inherits B ($p_{18}\\approx p_{20}$)'),
       (True, True): (PURPLE, 'inherits A and B'), (False, False): (GRAY, 'inherits neither')}
seen = set()
for i, (e, A, B, sg) in enumerate(rows, 1):
    col, nm = cls[(A, B)]
    ax.scatter(i, e, s=18 if i > 2 else 34, color=col, edgecolor='white', lw=0.4, zorder=3)
    seen.add((A, B))
ax.set_yscale('log'); ax.set_xlim(0, 49); ax.set_ylim(5e-5, 6)
ax.axhline(0.07, color=MUTED, lw=0.5, ls=(0, (2, 2))); ax.axhline(0.2, color=MUTED, lw=0.5, ls=(0, (2, 2)))
ax.text(48.5, 0.075, '0.07', fontsize=6.5, color=MUTED, ha='right', va='bottom')
ax.text(48.5, 0.21, '0.2', fontsize=6.5, color=MUTED, ha='right', va='bottom')
ax.annotate(r'$1.52\cdot10^{-4}$', (1, rows[0][0]), xytext=(7, -2), textcoords='offset points', fontsize=7, color=INK)
ax.annotate(r'$6.10\cdot10^{-4}$', (2, rows[1][0]), xytext=(7, -2), textcoords='offset points', fontsize=7, color=INK)
ax.set_xticks([1, 8, 9, 16, 24, 32, 40, 48])
ax.set_xlabel('completion, ranked by closing error', fontsize=8)
ax.set_ylabel(r'$|\,|p_{17}-p_{19}|-1\,|$', fontsize=8)
ax.grid(axis='y', color=GRID, lw=0.5, which='major'); ax.set_axisbelow(True)
for s in ('top', 'right'):
    ax.spines[s].set_visible(False)
ax.tick_params(labelsize=7, length=2)
from matplotlib.lines import Line2D
hs = [Line2D([], [], marker='o', ls='', color=cls[k][0], ms=4.5, mec='white', mew=0.4, label=cls[k][1])
      for k in ((True, False), (False, True), (True, True), (False, False))]
ax.legend(handles=hs, fontsize=6.6, frameon=False, loc='lower right', bbox_to_anchor=(1.0, 0.12), ncol=2, handletextpad=0.2, columnspacing=0.8)
fig.savefig(HERE / 'fig_branches.pdf', bbox_inches='tight', pad_inches=0.02)
fig.savefig(HERE / 'fig_branches.png', dpi=220, bbox_inches='tight', pad_inches=0.02)
print('figures written; best errors', [round(r[0], 7) for r in rows[:3]])
