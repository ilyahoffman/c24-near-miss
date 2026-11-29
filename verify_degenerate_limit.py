#!/usr/bin/env python3
"""Certified checks for Section 5 (the degenerate origin of the near miss).

Python standard library only. Reuses the exact-rational Banach certificate and the
outward-rounded integer interval arithmetic of verify_certified_near_miss.py, so every
inequality printed as CERTIFIED holds for the exact core root, not for a float model.

Checks:
  0. Constants quoted in the text: Banach q, eta, ||B||, L; the sharper enclosure of
     |p17-p19|^2; the closing error of the second best completion.
  1. delta10 = |p10 - T| - 1 and delta14 = |p14 - T'| - 1, where
     T = (1/2, sqrt(3)/2) and T' = (1/2, -sqrt(3)/2) are the two points at unit
     distance from both p0 = (0,0) and p4 = (1,0).
  2. The three close pairs of the best completion (16/21, 17/4, 19/0) and the three
     close pairs of the second best completion (18/20, 17/0, 19/4).
  3. Separation of the second best completion (it has no pair closer than the core's own).
  4. The first-order decomposition |p17-p19|^2 = 1 + 2(a-b)_x + |a-b|^2 for the best
     completion, a = p17 - p4, b = p19 - p0.
  5. The accidental near-unit non-edge 8-19 of the best completion.
  6. For all 48 completions: which of the coincidences A (|p16-p21| < 1/100) and
     B (|p18-p20| < 1/20) each inherits, and the separation of closing errors:
     the eight smallest errors (all < 0.07) occur on completions inheriting A or B,
     and every completion inheriting neither has closing error > 0.2; a completion inherits
     a full degeneration (A or B, with 17 and 19 within 0.1 of the ports predicted by
     Lemma 5.1) iff its closing error is < 0.07 (eight completions: four A, four B);
     20 of the 28 completions of type A or B err by > 0.07.
"""
import itertools
import sys
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import verify_certified_near_miss as V  # noqa: E402  (same directory, stdlib only)

S = V.S
Int = V.Int


def frac_int(q):
    """Tight outward enclosure of a rational number q at scale S."""
    q = F(q)
    lo = (q.numerator * S) // q.denominator
    hi = -((-q.numerator * S) // q.denominator)
    return Int(lo, hi)


def dist(p, q):
    return V.squared_distance(p, q).sqrt()


def lo(x):
    return F(x.lo, S)


def hi(x):
    return F(x.hi, S)


def certify(name, cond):
    assert cond, 'FAILED: ' + name
    print('CERTIFIED:', name)


def build(initial, signs):
    p = dict(initial)
    for (v, a, b), s in zip(V.OUTER, signs[:4]):
        p[v] = V.circle(p[a], p[b], s)
    for (v, a, b), s in zip(V.INNER, signs[4:]):
        p[v] = V.circle(p[a], p[b], s)
    return p


def main():
    points, r, st = V.banach_check()
    box = V.setup_box(points, r)

    # 0. constants quoted in the text (Theorems 3.1, 1.1 and 4.1)
    certify('Banach constants: q < 3.05e-11, eta < 4.96e-13, ||B|| < 12, L < 1.93e-8',
            st['q'] < F(305, 10**13) and st['eps'] < F(496, 10**15) and st['Bn'] < 12
            and st['contraction'] < F(193, 10**10))

    half = frac_int(F(1, 2))
    sqrt3 = Int.exact(3).sqrt()
    T = (half, sqrt3 * half)
    Tm = (half, -(sqrt3 * half))

    # 1. distances of the ports p10, p14 from the unit circles around T, T'
    d10 = dist(box[10], T) - Int.exact(1)
    d14 = dist(box[14], Tm) - Int.exact(1)
    certify('-0.0023128 < delta10 = |p10-T|-1 < -0.0023127',
            lo(d10) > F(-23128, 10**7) and hi(d10) < F(-23127, 10**7))
    certify('-0.021191 < delta14 = |p14-Tprime|-1 < -0.021189',
            lo(d14) > F(-21191, 10**6) and hi(d14) < F(-21189, 10**6))
    d10m = dist(box[10], Tm) - Int.exact(1)
    d14p = dist(box[14], T) - Int.exact(1)
    certify('the other two port/apex distances are far from 1 (|.-1| > 0.25)',
            hi(d10m) < F(-1, 4) and lo(d14p) > F(1, 4))

    best = (1, -1, 1, -1, 1, 1)
    second = (1, -1, -1, 1, -1, 1)
    pb = build(box, best)
    ps = build(box, second)

    d2 = V.squared_distance(pb[17], pb[19])
    certify('best: 1.00030483 < |p17-p19|^2 < 1.00030486',
            lo(d2) > F(100030483, 10**8) and hi(d2) < F(100030486, 10**8))
    g2 = V.abs_gap_bounds(V.squared_distance(ps[17], ps[19]))
    certify('second: 6.0994e-4 < closing error < 6.0995e-4',
            g2[0] > F(60994, 10**8) and g2[1] < F(60995, 10**8))

    # 2. close pairs
    def pair(p, a, b, l, h, label):
        d = dist(p[a], p[b])
        certify('%s: %s < |p%d-p%d| < %s' % (label, l, a, b, h),
                lo(d) > F(l) and hi(d) < F(h))
    pair(pb, 16, 21, '0.008377', '0.008378', 'best')
    pair(pb, 17, 4, '0.005503', '0.005504', 'best')
    pair(pb, 19, 0, '0.008266', '0.008267', 'best')
    pair(ps, 18, 20, '0.04518', '0.04519', 'second')
    pair(ps, 17, 0, '0.05170', '0.05172', 'second')
    pair(ps, 19, 4, '0.04406', '0.04407', 'second')

    # 3. separation of the second best completion
    new = {16, 17, 18, 19, 20, 21}
    pairs_new = [dist(ps[a], ps[b]).lo for a, b in itertools.combinations(sorted(ps), 2)
                 if a in new or b in new]
    pairs_all = [dist(ps[a], ps[b]).lo for a, b in itertools.combinations(sorted(ps), 2)]
    certify('second: every pair involving a new vertex is > 0.044 apart',
            min(pairs_new) > F(44, 1000) * S)
    certify('second: all 24 points pairwise > 0.0281 apart',
            min(pairs_all) > F(281, 10000) * S)
    d1025 = dist(box[10], box[25])
    certify('core: 0.02819 < |p10-p25| < 0.02820 (closest core pair)',
            lo(d1025) > F(2819, 10**5) and hi(d1025) < F(2820, 10**5))
    core_pairs = [dist(box[a], box[b]).lo for a, b in itertools.combinations(sorted(box), 2)]
    certify('core: all 18 core points pairwise > 0.02819 apart',
            min(core_pairs) > F(2819, 10**5) * S)
    others = [dist(box[a], box[b]).lo for a, b in itertools.combinations(sorted(box), 2) if (a, b) != (10, 25)]
    certify('core: 10,25 is the closest pair; every other core pair is > 0.07 apart',
            min(others) > F(7, 100) * S)

    # 4. first-order decomposition (exact identity because p0 = (0,0), p4 = (1,0))
    ax = pb[17][0] - pb[4][0]
    bx = pb[19][0] - pb[0][0]
    amb = ((pb[17][0] - pb[4][0]) - (pb[19][0] - pb[0][0]),
           (pb[17][1] - pb[4][1]) - (pb[19][1] - pb[0][1]))
    amb2 = amb[0] * amb[0] + amb[1] * amb[1]
    certify('best: -0.004627 < (p17-p4)_x < -0.004626', lo(ax) > F(-4627, 10**6) and hi(ax) < F(-4626, 10**6))
    certify('best: -0.004772 < (p19-p0)_x < -0.004771', lo(bx) > F(-4772, 10**6) and hi(bx) < F(-4771, 10**6))
    certify('best: 1.452e-4 < (a-b)_x < 1.454e-4', lo(amb[0]) > F(1452, 10**7) and hi(amb[0]) < F(1454, 10**7))
    certify('best: 1.423e-5 < |a-b|^2 < 1.424e-5', lo(amb2) > F(1423, 10**8) and hi(amb2) < F(1424, 10**8))
    lhs = V.squared_distance(pb[17], pb[19])
    rhs = Int.exact(1) + amb[0] * Int.exact(2) + amb2
    certify('best: |p17-p19|^2 and 1 + 2(a-b)_x + |a-b|^2 enclosures overlap (identity check)',
            lhs.lo <= rhs.hi and rhs.lo <= lhs.hi)

    # 5. accidental near-unit non-edge 8-19
    d819 = dist(pb[8], pb[19])
    certify('best: 0.99968 < |p8-p19| < 0.99970 (non-edge; p8 is unit from p0 and p19 is near p0)',
            lo(d819) > F(99968, 10**5) and hi(d819) < F(99970, 10**5))

    # 5b. no non-edge of the best completion has length exactly one
    graph = {tuple(sorted(e)) for e in V.GRAPH}
    gaps = []
    for a_, b_ in itertools.combinations(sorted(pb), 2):
        if (a_, b_) in graph:
            continue
        d = dist(pb[a_], pb[b_])
        g = V.abs_gap_bounds(V.squared_distance(pb[a_], pb[b_]))
        gaps.append((g[0], a_, b_))
    gaps.sort()
    certify('best: all %d non-edges have | |p_u-p_v| - 1 | > 0.0003; the only one below 0.0019 is %d-%d'
            % (len(gaps), gaps[0][1], gaps[0][2]),
            len(gaps) == 276 - 46 and gaps[0][0] > F(3, 10**4) and gaps[1][0] > F(19, 10**4)
            and (gaps[0][1], gaps[0][2]) == (8, 19))

    # 6. all 48 completions: inherited coincidences and closing errors
    rows = []
    for outer in itertools.product((-1, 1), repeat=4):
        p = dict(box)
        for (v, a, b), s in zip(V.OUTER, outer):
            p[v] = V.circle(p[a], p[b], s)
        q1 = V.squared_distance(p[16], p[18])
        q2 = V.squared_distance(p[20], p[21])
        if q1.lo > 4 * S or q2.lo > 4 * S:
            continue
        for inner in itertools.product((-1, 1), repeat=2):
            p2 = build(box, outer + inner)
            e = V.abs_gap_bounds(V.squared_distance(p2[17], p2[19]))
            dA = dist(p2[16], p2[21])
            dB = dist(p2[18], p2[20])
            # coincidence flags must be decided by the enclosure
            assert hi(dA) < F(1, 100) or lo(dA) > F(1, 2)
            assert hi(dB) < F(1, 20) or lo(dB) > F(1, 2)
            near = {}
            for a_, b_ in ((17, 4), (19, 0), (17, 0), (19, 4)):
                dd = dist(p2[a_], p2[b_])
                assert hi(dd) < F(1, 10) or lo(dd) > F(3, 10), 'port-proximity flag undecided'
                near[(a_, b_)] = hi(dd) < F(1, 10)
            fA = hi(dA) < F(1, 100) and near[(17, 4)] and near[(19, 0)]
            fB = hi(dB) < F(1, 20) and near[(17, 0)] and near[(19, 4)]
            rows.append({'signs': outer + inner, 'lo': e[0], 'hi': e[1],
                         'A': hi(dA) < F(1, 100), 'B': hi(dB) < F(1, 20), 'fullA': fA, 'fullB': fB})
    assert len(rows) == 48
    rows.sort(key=lambda z: z['lo'])
    flagged = [z for z in rows if z['A'] or z['B']]
    clean = [z for z in rows if not (z['A'] or z['B'])]
    certify('the 48 completions split as %d inheriting A or B and %d inheriting neither'
            % (len(flagged), len(clean)), len(flagged) + len(clean) == 48)
    small = [z for z in rows if z['hi'] < F(7, 100)]
    certify('exactly eight completions have closing error < 0.07, and all inherit A or B',
            len(small) == 8 and all(z['A'] or z['B'] for z in small)
            and all(z['lo'] > F(7, 100) for z in rows if z not in small))
    certify('every completion inheriting neither A nor B has closing error > 0.2',
            min(z['lo'] for z in clean) > F(2, 10))
    full = [z for z in rows if z['fullA'] or z['fullB']]
    certify('a completion inherits a full degeneration (A: 16~21, 17~4, 19~0 or B: 18~20, 17~0, 19~4,'
            ' 17/19 pairs within 0.1, 16-21 within 0.01, 18-20 within 0.05) iff its closing error is < 0.07;'
            ' there are %d such (%d of kind A, %d of kind B, none of both)'
            % (len(full), sum(z['fullA'] for z in rows), sum(z['fullB'] for z in rows)),
            all((z['fullA'] or z['fullB']) == (z['hi'] < F(7, 100)) for z in rows)
            and all(z['hi'] < F(7, 100) or z['lo'] > F(7, 100) for z in rows)
            and len(full) == 8 and sum(z['fullA'] for z in rows) == 4 and sum(z['fullB'] for z in rows) == 4
            and not any(z['fullA'] and z['fullB'] for z in rows))
    certify('20 of the 28 completions of type A or B have closing error > 0.07',
            sum(1 for z in flagged if z['lo'] > F(7, 100)) == 20 and len(flagged) == 28)
    certify('the best completion inherits A only; the second best inherits B only',
            rows[0]['signs'] == best and rows[0]['A'] and not rows[0]['B']
            and rows[1]['signs'] == second and rows[1]['B'] and not rows[1]['A'])
    print('  counts: A only %d, B only %d, both %d, neither %d' % (
        sum(z['A'] and not z['B'] for z in rows), sum(z['B'] and not z['A'] for z in rows),
        sum(z['A'] and z['B'] for z in rows), len(clean)))
    print('  best clean completion: signs %s, error in [%.6f, %.6f]' % (
        clean[0]['signs'], float(clean[0]['lo']), float(clean[0]['hi'])))
    print('  delta10 enclosure: [%.12f, %.12f]' % (float(lo(d10)), float(hi(d10))))
    print('  delta14 enclosure: [%.12f, %.12f]' % (float(lo(d14)), float(hi(d14))))
    print('NOT PROVED: anything about other core roots, other graphs, or global optimality')


if __name__ == '__main__':
    main()
