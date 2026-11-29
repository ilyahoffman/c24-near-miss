#!/usr/bin/env python3
"""Self-contained exact certificate for the ABSTRACT graph C24.

No network access or third-party packages needed (Python 3.10+).
Run: python3 C24_verify_graph.py [--full-sparsity-scan] [--export]

This DOES NOT check Euclidean coordinates.
"""
import argparse
import json
from array import array
from functools import reduce

V = tuple(range(22)) + (24, 25)
E = (
 (0,4),(0,8),(0,13),(0,15),(0,16),(0,20),
 (1,5),(1,8),(1,9),(1,14),
 (2,6),(2,9),(2,10),(2,15),(2,24),
 (3,7),(3,8),(3,10),(3,11),(3,25),
 (4,9),(4,11),(4,12),(4,18),(4,21),
 (5,10),(5,12),(5,13),
 (6,11),(6,13),(6,14),
 (7,12),(7,14),(7,15),
 (10,16),(10,21),(12,24),(13,25),
 (14,18),(14,20),
 (16,17),(17,18),(17,19),(19,20),(19,21),(24,25)
)
CORE = frozenset(range(16)) | frozenset((24,25))
P = 1000000007
assert len(V)==24 and len(E)==46 and tuple(sorted(E))==E

def adjacency(vertices=V,edges=E):
    a={v:set() for v in vertices}
    for u,v in edges:
        a[u].add(v);a[v].add(u)
    return a

def colorings(vertices,edges,limit=3,first_only=False):
    """Proper colourings modulo permutation of colour labels."""
    a=adjacency(vertices,edges)
    order=sorted(vertices,key=lambda v:(-len(a[v]),v))
    assigned={};solutions=[]
    def dfs(i,used):
        if i==len(order):
            solutions.append(tuple(assigned[v] for v in sorted(vertices)))
            return first_only
        v=order[i]
        banned={assigned[w] for w in a[v] if w in assigned}
        for c in range(min(limit,used+1)):
            if c in banned:continue
            assigned[v]=c
            if dfs(i+1,max(used,c+1)):return True
            del assigned[v]
        assigned.pop(v,None)
        return False
    dfs(0,0)
    return solutions

def det_mod(A,p):
    """Exact modular Gaussian elimination; matrix entries are integers mod p."""
    n=len(A); ans=1
    for j in range(n):
        pivot=next((i for i in range(j,n) if A[i][j]%p),None)
        if pivot is None:return 0
        if pivot != j:
            A[j],A[pivot]=A[pivot],A[j]
            ans=-ans
        d=A[j][j]%p
        ans=(ans*d)%p
        inv=pow(d,-1,p)
        for i in range(j+1,n):
            a=A[i][j]%p
            if not a: continue
            q=a*inv%p
            A[i][j]=0
            for k in range(j+1,n):
                A[i][k]=(A[i][k]-q*A[j][k])%p
    return ans%p

def rigidity_minor_residues():
    """Delete x_0, y_0, y_4 columns of rigidity matrix; delete each row e."""
    x={v:(v*v+17*v+23)%P for v in V}
    y={v:(v**3+11*v*v+57)%P for v in V}
    omit={(0,'x'),(0,'y'),(4,'y')}
    cols=[(v,c) for v in V for c in ('x','y') if (v,c) not in omit]
    assert len(cols)==45 and x[0]!=x[4]
    pos={z:i for i,z in enumerate(cols)}
    rows=[]
    for u,v in E:
        row=[0]*len(cols)
        for w,sgn in ((u,1),(v,-1)):
            if (w,'x') in pos:row[pos[w,'x']]=(sgn*(x[u]-x[v]))%P
            if (w,'y') in pos:row[pos[w,'y']]=(sgn*(y[u]-y[v]))%P
        rows.append(row)
    residues=[]
    for i in range(len(E)):
        A=[row.copy() for j,row in enumerate(rows) if j!=i]
        residues.append(det_mod(A,P))
    return residues

def full_sparsity_scan():
    """Independent 2^24 exhaustive sparsity check; optional (seconds, ~17MB)."""
    ix={v:i for i,v in enumerate(V)}
    a=[0]*len(V)
    for u,v in E:
        a[ix[u]]|=1<<ix[v]
        a[ix[v]]|=1<<ix[u]
    N=1<<len(V)
    counts=array('B',[0])*N
    tight=0
    for s in range(1,N):
        b=s&-s; i=b.bit_length()-1;prev=s^b
        m=counts[prev]+(a[i]&prev).bit_count()
        counts[s]=m
        if s<N-1 and s.bit_count()>=2:
            assert m <= 2*s.bit_count()-3,(s,m)
            tight+=(m==2*s.bit_count()-3)
    assert counts[N-1]==46
    return tight

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--full-sparsity-scan',action='store_true')
    ap.add_argument('--export',action='store_true')
    args=ap.parse_args()
    a=adjacency()
    assert all(len(a[v])>=3 for v in V)
    assert all(not (a[u]&a[v]) for u,v in E), 'triangle'
    for i,u in enumerate(V):
        for v in V[i+1:]:
            assert len(a[u]&a[v]) <= 1, '4-cycle'
    assert all(y in a[x] for x,y in zip((0,16,17,19,20),(16,17,19,20,0)))

    ce=tuple((u,v) for u,v in E if u in CORE and v in CORE)
    cc=colorings(tuple(sorted(CORE)),ce)
    assert len(cc)==20
    idx={v:i for i,v in enumerate(sorted(CORE))}
    for c in cc:
        assert c[idx[0]]!=c[idx[4]]
        assert c[idx[10]]==c[idx[14]]
        assert c[idx[10]] not in (c[idx[0]],c[idx[4]])
    removed=(17,19)
    rest=tuple(e for e in E if e!=removed)
    rc=colorings(V,rest)
    assert len(rc)==20
    j={v:i for i,v in enumerate(V)}
    assert all(c[j[17]]==c[j[19]] for c in rc)
    # The graph cannot be 3-coloured: every core 3-colouring forces
    # 16,20 to one colour, 18,21 to a second, and 17,19 to the third.
    # A fourth colour for 17 in a 3-colouring of G-(17,19) is valid.
    witness4=list(rc[0]);witness4[j[17]]=3
    assert all(witness4[j[u]]!=witness4[j[v]] for u,v in E)
    witnesses={}
    for e in E:
        remaining=tuple(f for f in E if f!=e)
        w=colorings(V,remaining,first_only=True)
        assert len(w)==1,('not edge-critical',e)
        assert all(w[0][j[u]]!=w[0][j[v]] for u,v in remaining)
        witnesses[f'{e[0]}-{e[1]}']=''.join(str(c) for c in w[0])
    # Every edge deletion has a 3-colouring; as all vertices have incident
    # edges, every vertex deletion is a subgraph of some edge deletion.
    res=rigidity_minor_residues()
    assert len(res)==46 and all(r for r in res)
    prod=reduce(lambda z,d:z*d%P,res,1)
    assert prod==611393832,(prod,res)
    print('PASS 24 vertices / 46 edges / girth five')
    print('PASS 20 core 3-colorings; all force the 0/4/10/14 port pattern')
    print('PASS 46 explicit 3-colorings after deleting any one edge')
    print('PASS four-colorability, non-three-colorability, vertex/edge criticality')
    print(f'PASS all 46 reduced 45x45 rigidity determinants nonzero mod {P}')
    print(f'CHECKSUM product of ordered determinants = {prod} (mod {P})')
    print('CONCLUSION C24 is a (2,3)-rigidity circuit, and K18 is Laman')
    if args.full_sparsity_scan:
        t=full_sparsity_scan()
        assert t==81
        print(f'PASS independent exhaustive sparsity scan: {t} tight proper subsets')
    if args.export:
        result={
          'note':'Graph combinatorics only; no Euclidean coordinates verified',
          'vertex_order':list(V),
          'edges':[list(e) for e in E],
          'core_vertices':sorted(CORE),
          'core_colorings_mod_perm':[''.join(map(str,c)) for c in cc],
          'edge_deletion_3color_witnesses':witnesses,
          'rigidity_prime':P,
          'rigidity_x':'v^2+17v+23',
          'rigidity_y':'v^3+11v^2+57',
          'rigidity_deleted_columns':['(0,x)','(0,y)','(4,y)'],
          'rigidity_minor_residues':[{'edge':list(e),'det_mod_p':r} for e,r in zip(E,res)],
          'rigidity_checksum_mod_p':prod}
        with open('C24_certificates.json','w',encoding='utf8') as f:
            json.dump(result,f,ensure_ascii=False,indent=2)
        print('Exported C24_certificates.json')

if __name__=='__main__':main()
