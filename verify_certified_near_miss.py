#!/usr/bin/env python3
"""Exact rational+outward-fixed-point verification of the geometric near miss.

This script is self-contained (Python stdlib) and does not rely on numeric rank
or floating-point geometry to establish its rigorous claims.

1. Verifies a rational Banach contraction certificate for a 32-equation/32-variable
   18-vertex exact unit framework pinned at p0=(0,0), p4=(1,0).
2. Encloses every root coordinate in a cube of radius 10^-10.
3. Propagates enclosing boxes through 6 exact unit-circle intersections.
4. Proves 24 vertices distinct, 45 selected edges exactly unit by construction,
   and 1.00015240 < length(17,19) < 1.00015242.
5. Checks all 16 outer sign choices; 4 impossible, 12 with four internal
   completions: 48 real placements; proves the published signs uniquely minimize
   |length(17,19)-1| within this fixed core root.

Authoritative source: K18_root45_rational_certificate.json.
No broader search optimality or nonexistence of other C24 exact realizations is claimed.
"""
import csv
import itertools
import json
from fractions import Fraction as F
from functools import reduce
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
P = json.loads((HERE/'K18_root45_rational_certificate.json').read_text())
DATA = json.loads((HERE/'source_numeric_coordinates.json').read_text())
GRAPH = {tuple(z) for z in DATA['edges']}
CORE = {int(z) for z in P['vertex_order']}
CORE_EDGES = {tuple(z) for z in P['edge_order_for_equations']} | {(0,4)}
OUTER = ((16,0,10), (18,4,14), (20,0,14), (21,4,10))
INNER = ((17,16,18), (19,20,21))
TAIL = {tuple(sorted((v,a))) for v,a,b in OUTER+INNER} | {tuple(sorted((v,b))) for v,a,b in OUTER+INNER}
assert CORE_EDGES | TAIL | {(17,19)} == GRAPH
assert len(CORE)==18 and len(CORE_EDGES)==33 and len(TAIL)==12 and len(GRAPH)==46

# Validate fixed-point signs: choose S divisible by both finite decimal denominators.
S = 10**32
class Int:
    __slots__=('lo','hi')
    def __init__(self,lo,hi=None):
        self.lo=int(lo); self.hi=int(lo if hi is None else hi)
        assert self.lo<=self.hi
    @staticmethod
    def exact(n):
        assert isinstance(n,int)
        return Int(n*S)
    def __add__(self,b):
        b=as_int(b)
        return Int(self.lo+b.lo,self.hi+b.hi)
    __radd__=__add__
    def __neg__(self):return Int(-self.hi,-self.lo)
    def __sub__(self,b):return self+-as_int(b)
    def __rsub__(self,b):return as_int(b)+-self
    def __mul__(self,b):
        b=as_int(b)
        p=[x*y for x in (self.lo,self.hi) for y in (b.lo,b.hi)]
        lo,hi=min(p),max(p)
        return Int(lo//S,-(-hi//S))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=as_int(b)
        assert b.lo>0 or b.hi<0, 'denominator interval crosses zero'
        w=[F(x*S,y) for x in (self.lo,self.hi) for y in (b.lo,b.hi)]
        lo,hi=min(w),max(w)
        return Int(lo.numerator//lo.denominator,-(-hi.numerator//hi.denominator))
    def sqrt(self):
        assert self.lo>=0
        a=isqrt(self.lo*S)
        b=isqrt(self.hi*S)
        if b*b<self.hi*S:b+=1
        return Int(a,b)
    def __repr__(self):return '[%s/%s,%s/%s]'%(self.lo,S,self.hi,S)

def as_int(z):
    if isinstance(z,Int):return z
    if isinstance(z,int):return Int.exact(z)
    raise TypeError(type(z))

def squared_distance(p,q):
    dx=p[0]-q[0]; dy=p[1]-q[1]
    return dx*dx+dy*dy

def circle(p,q,sign):
    """Both intersections of radius-one circles around p,q (sign +/-1)."""
    assert sign in (-1,1)
    u=(q[0]-p[0],q[1]-p[1]);ss=u[0]*u[0]+u[1]*u[1]
    assert ss.lo>0 and ss.hi<4*S, 'circles not certified transversal'
    w=((4-ss)/ss).sqrt()/2
    return ((p[0]+q[0])/2-sign*w*u[1], (p[1]+q[1])/2+sign*w*u[0])

def banach_check():
    D=P['coordinate_denominator']; BD=P['B_denominator']
    r=F(1,P['ball_radius_denominator'])
    free=P['free_vertex_order']; col=[(v,j) for v in free for j in range(2)]
    pos={a:i for i,a in enumerate(col)}
    points={int(k):tuple(F(a,D) for a in xy) for k,xy in P['coordinates_numerators'].items()}
    eq=[tuple(e) for e in P['edge_order_for_equations']]
    B=[[F(c,BD) for c in row] for row in P['B_approx_inv_numerators']]
    assert len(eq)==32 and len(free)==16 and len(B)==32
    f=[];J=[]
    for u,v in eq:
        dx=points[u][0]-points[v][0]; dy=points[u][1]-points[v][1]
        f.append(dx*dx+dy*dy-1)
        row=[F(0)]*32
        for vertex,sgn in ((u,1),(v,-1)):
            for j,diff in enumerate((dx,dy)):
                if (vertex,j) in pos:
                    row[pos[(vertex,j)]]=2*sgn*diff
        J.append(row)
    bn=max(sum(map(abs,row)) for row in B)
    q=max(sum(abs(F(i==j)-sum(B[i][k]*J[k][j] for k in range(32))) for j in range(32)) for i in range(32))
    eps=max(abs(sum(B[i][k]*f[k] for k in range(32))) for i in range(32))
    # f has quadratic equations; its Jacobian changes by at most 16*r in infinity norm.
    contraction=q+16*r*bn
    assert r==F(1,10**10)
    assert q<F(1,2) and eps<r/2 and contraction<F(1,2)
    assert all(points[0][j]==0 for j in range(2)) and points[4]==(F(1),F(0))
    return points,r,{'q':q,'eps':eps,'Bn':bn,'contraction':contraction}

def setup_box(points,r):
    width=(r.numerator*S)//r.denominator
    assert F(width,S)==r
    p={}
    for v,xy in points.items():
        coord=[]
        for val in xy:
            n=val.numerator*S//val.denominator
            assert F(n,S)==val
            coord.append(Int(n,n) if v in (0,4) else Int(n-width,n+width))
        p[v]=tuple(coord)
    return p

def abs_gap_bounds(d2):
    # We use the *distance* residual, never |d^2-1| as a stand-in.
    dist=d2.sqrt()
    if dist.lo>S: return (F(dist.lo-S,S),F(dist.hi-S,S))
    if dist.hi<S: return (F(S-dist.hi,S),F(S-dist.lo,S))
    return (F(0),F(max(S-dist.lo,dist.hi-S),S))

def check_all():
    points,r,stats=banach_check()
    initial=setup_box(points,r)
    records=[]; impossible=[]
    for signs in itertools.product((-1,1),repeat=4):
        p=dict(initial)
        for (v,a,b),sgn in zip(OUTER,signs):p[v]=circle(p[a],p[b],sgn)
        q1=squared_distance(p[16],p[18]);q2=squared_distance(p[20],p[21])
        if q1.lo>4*S or q2.lo>4*S:
            impossible.append(signs)
            continue
        assert q1.lo>0 and q1.hi<4*S
        assert q2.lo>0 and q2.hi<4*S
        for rest in itertools.product((-1,1),repeat=2):
            p2=dict(p)
            for (v,a,b),sgn in zip(INNER,rest):p2[v]=circle(p2[a],p2[b],sgn)
            d2=squared_distance(p2[17],p2[19]); gap=abs_gap_bounds(d2)
            all_sq=[squared_distance(p2[u],p2[v]).lo for u,v in itertools.combinations(sorted(p2),2)]
            assert min(all_sq)>0, 'all 48 branches are injective'
            records.append({'signs':tuple(signs)+tuple(rest),'lo':gap[0],'hi':gap[1],
                            'd2_lo':F(d2.lo,S),'d2_hi':F(d2.hi,S),
                            'min_sq':F(min(all_sq),S)})
    assert len(impossible)==4 and len(records)==48
    records.sort(key=lambda x:x['lo'])
    champion,runner=records[:2]
    assert champion['signs']==(1,-1,1,-1,1,1)
    assert champion['hi']<runner['lo']
    # Prove strict rational bounds for the actual edge length.
    d2lo=champion['d2_lo']; d2hi=champion['d2_hi']
    assert d2lo>F(100015240,10**8)**2
    assert d2hi<F(100015242,10**8)**2
    assert champion['min_sq']>F(55,10**4)**2 # all 24 actual points separated by >0.0055
    print('CERTIFIED: exact unit-distance K18 core root in rational radius r=1e-10')
    print('Banach q < 3.05e-11:',stats['q']<F(305,10**13))
    print('Banach e < 4.96e-13:',stats['eps']<F(496,10**15))
    print('L=q+16r||B||inf < 1.93e-8:',stats['contraction']<F(193,10**10))
    print('CERTIFIED: 45 designated edges of exact length one, by circle construction')
    print('CERTIFIED: 24 pairwise distinct points; min distance > 0.0055')
    print('CERTIFIED: closing length in (1.00015240, 1.00015242)')
    print('CERTIFIED: 4 impossible outer sign choices, 48 exact injective continuations')
    print('CERTIFIED: unique smallest closure error among those 48 continuations')
    print('  champion signs:',champion['signs'])
    print('  champion residual interval: [%.12f, %.12f]'%(float(champion['lo']),float(champion['hi'])))
    print('  runner-up signs:',runner['signs'])
    print('  runner-up residual interval: [%.12f, %.12f]'%(float(runner['lo']),float(runner['hi'])))
    print('NOT PROVED: global optimality across all K18 realizations or graph choices')
    out=HERE/'branches_48_certified.csv'
    with out.open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['rank','outer_signs','inner_signs','lower_gap','upper_gap'])
        for i,rec in enumerate(records,1):
            writer.writerow([i,''.join('+' if x>0 else '-' for x in rec['signs'][:4]),
                             ''.join('+' if x>0 else '-' for x in rec['signs'][4:]),
                             '%.14g'%float(rec['lo']), '%.14g'%float(rec['hi'])])
    return records

if __name__=='__main__':check_all()
