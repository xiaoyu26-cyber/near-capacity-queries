"""B.4.15. Python 3.10+. Run without -O. No SAT/optimization package required."""
import json
from pathlib import Path
from functools import lru_cache
from itertools import combinations

if not __debug__:
    raise SystemExit("Please run without -O")

def ones(u):
    while u:
        bit = u & -u
        yield bit
        u -= bit

def rev(u,k):
    return int(f'{u:0{k}b}'[::-1],2)

def build(q, saved):
    """Coordinates: core, ordinary high-priority sources, low sources in ascending order.
    In the output integer the first question has weight N. Later bits are little endian.
    saved=1 is the common-hit subclass. saved=0 is the nested comparison.
    """
    k=saved
    assert 0 <= k <= min(4,q-1)
    n=1<<(q-1)
    g=2*n-2
    s=1<<(q-k-1)
    if k:
        d=json.loads(Path(__file__).with_name(f'q{k+1}.json').read_text())
        assert d['q']==k+1 and len(d['rows'])==k and len(d['hit_masks'])==1<<k
    else:
        # One unused high label, all remaining high labels are ordinary.
        d={'m':0,'hit_masks':[-1],'rows':[]}
    m=d['m']
    core=(1<<m)-1
    high=(1<<(n-1))-1
    lo=lambda j:1<<(n-2+j)
    priority=[]
    witness={rev(t,q-1):lo(t) for t in range(1,n)}
    for j in range(n):
        a=d['hit_masks'][j] if j<1<<k else 0
        if a==-1: continue
        if a:
            assert 0<a<=core and a.bit_count()<=2
            witness[n+j]=a
        else:
            b=1<<(m+len(priority))
            priority.append((j,b))
            witness[n+j]=b
    assert len(priority)+m==n-1
    pri=high^core
    rows=[[(b,0) for b in ones(high)]]
    flips=[0]
    # A low label t in the small table becomes a block t*s,...,(t+1)*s-1.
    def block(t):
        return ((1<<s)-1)<<(n-2+t*s)
    for i in range(q-1):
        flip=d['rows'][i]['flip'] if i<k else 0
        assert flip in (0,1)
        flips.append(flip)
        terms=[]
        prev=0
        for j,b in priority:
            if ((j>>i)&1)^flip:
                terms.append((b,prev))
            prev|=b
        if i<k:
            for a,b,c,e in d['rows'][i]['terms']:
                assert min(a,b,c,e)>=0 and (a|b)<=core and (a&b)==(c&e)==0
                assert (c|e)<1<<((1<<k)-1) and c.bit_count()<=1
                assert not (a|b)&(1<<i)
                assert not (c|e)&((1<<((1<<(k-i-1))-1))-1)
                zeros=pri|b|sum(block(t.bit_length()) for t in ones(e))
                if c:
                    terms.extend((a|u,zeros) for u in ones(block(c.bit_length())))
                else:
                    terms.append((a,zeros))
        else:
            prev=high
            for t in range(n-1,0,-1):
                if rev(t,q-1)>>i&1:terms.append((lo(t),prev))
                prev|=lo(t)
        rows.append(terms)
    for row in rows:
        assert len(row)<=g
        assert all(not a&b and (a|b)<1<<g for a,b in row)
    return g,n,m,priority,witness,rows,flips

def support(terms):
    """Canonical reduced ordered decision diagram, exact essential variables."""
    nodes={}
    @lru_cache(None)
    def reduce_row(ts):
        if not ts:return 0
        if (0,0) in ts:return 1
        bit=1<<(max((p|z).bit_length() for p,z in ts)-1)
        left=reduce_row(frozenset((p,z&~bit) for p,z in ts if not p&bit))
        right=reduce_row(frozenset((p&~bit,z) for p,z in ts if not z&bit))
        if left==right:return left
        return nodes.setdefault((bit,left,right),len(nodes)+2)
    root=reduce_row(frozenset(terms))
    assert root>=2
    return sum({bit for bit,_,_ in nodes})

def check_cells(plan):
    """A disjoint partition. Within each cell evaluate conjunctions on all completions."""
    g,n,m,P,W,rows,flips=plan
    k=n.bit_length()-1
    low=((1<<(n-1))-1)<<(n-1)
    high=(1<<(n-1))-1
    checks=volume=0
    used=set()
    for t in range(n):
        low1=1<<(n-2+t) if t else 0
        low0=low&~((low1<<1)-1) if t else low
        prior=0
        for j,b in P+[(None,0)]:
            for h in range(1<<m):
                pos=h|b|low1
                neg=(((1<<m)-1)^h)|prior|low0
                assert not pos&neg
                ans=0
                for i,(row,flip) in enumerate(zip(rows,flips,strict=True)):
                    forced=any((p&pos)==p and (z&neg)==z for p,z in row)
                    possible=any(not ((p&neg)|(z&pos)) for p,z in row)
                    assert forced==possible,(t,j,h,i)
                    if forced^flip:ans|=n if i==0 else 1<<(i-1)
                if b:assert ans==n+j
                elif h:assert ans>=n
                else:assert ans==rev(t,k)
                if ans:
                    w=W[ans]
                    assert (w&(pos|neg))==w and (w&pos).bit_count()==1
                else:assert neg==(1<<g)-1
                checks+=1
                volume+=1<<(g-(pos|neg).bit_count())
                used.add(ans)
            prior|=b
    assert volume==1<<g and used==set(W)|{0}
    return checks,volume

def relation(W,g):
    basis={}
    relations=[]
    for j,w in W.items():
        coeff=1<<j
        while w:
            r=w.bit_length()
            if r not in basis:
                basis[r]=(w,coeff)
                break
            v,c=basis[r]
            w^=v
            coeff^=c
        else:relations.append(coeff)
    assert len(basis)==g and len(relations)==len(W)-g
    return [t.bit_length()-1 for t in ones(relations[0])] if relations else []


def check_matrices(plan):
    """Build the literal matrices, close the base rectangles, and extract every
    possible supplement from the original left generators. No sampling."""
    g,N,m,P,W,rows,flips=plan
    n=3*g
    all_sources=(1<<g)-1
    markers=[(j,all_sources) for j in range(g,n)]
    markers.extend((j,1<<i) for j in range(g) for i in range(g,n))
    ell=n+len(markers)
    U=(1<<ell)-1
    F=((1<<(2*n))-1)<<ell
    own=[1<<j for j in range(n)]
    spill=[0]*n
    for t,(j,mask) in enumerate(markers):
        own[j]|=1<<(n+t)
        for u in ones(mask):
            spill[u.bit_length()-1]|=1<<(n+t)
    a=[own[j]|(1<<(ell+2*j+b))|(spill[j] if b==0 else 0)
       for j in range(n) for b in (0,1)]
    R=[(U^own[j])|F|(1<<(ell+2*n+j)) for j in range(n)]
    left=a+R
    base=[(j,n+j) for j in range(n)]+[(j,) for j in range(2*n,4*n)]
    missing=1<<n
    for row in rows:
        guards=[]
        for j in range(n):
            for sigma in (0,1):
                v=0
                for slot,(pos,neg) in enumerate(row):
                    if ((pos if sigma else neg)>>j)&1:continue
                    v|=a[2*slot]
                guards.append(v)
        cols=[R[g]|missing]*n+[R[g]]*n+guards
        fixed=[0]*(4*n)
        for index in base:
            common=-1
            for j in index:common&=cols[j]
            fill=0
            for v in left:
                if v&common==v:fill|=v
            for j in index:fixed[j]|=fill
        assert all((fixed[j]^cols[j])==(missing if j<n else 0) for j in range(4*n))
        recovered=[]
        for v in left:
            if not v&missing or any(v&c!=v for c in cols[:n]):continue
            pos=neg=0
            for j in range(n):
                accepts_hit=(guards[2*j]&v)==v
                accepts_miss=(guards[2*j+1]&v)==v
                if not accepts_hit and not accepts_miss:break
                if not accepts_miss:pos|=1<<j
                if not accepts_hit:neg|=1<<j
            else:
                assert (pos|neg)<=all_sources
                recovered.append((pos,neg))
        assert sorted(recovered)==sorted(row)
    return ell+3*n,4*n

def check(q,k):
    plan=build(q,k)
    g,n,m,P,W,rows,flips=plan
    checks,vol=check_cells(plan)
    dims=check_matrices(plan)
    deps=[support(row) for row in rows]
    counts=[x.bit_count() for x in deps]
    expected=[n-1]+[g-(1<<(q-2-i))+1-int(i<k) for i in range(q-1)]
    assert counts==expected
    assert sum(counts)==q*g-((1<<q)-1-q)-k
    cir=relation(W,g)
    cut=[int(len({int(bool(x&bit)) for x in cir})==2)
         for bit in [n]+[1<<i for i in range(q-1)]]
    assert sum(cut)==k and not cut[0]
    if k==1:assert all(v.bit_count()==1 for v in W.values())
    print(f'q={q} saved={k} g={g}  D={counts}  C={sum(counts)}')
    print(f'  cells={checks} volume={vol} matrix={dims} terms={list(map(len,rows))}')
    print(f'  relation={cir} cuts={cut} private={sum(sum(bool(b&d) for d in deps)==1 for b in ones((1<<g)-1))}')

def check_graph_bound(q):
    # Every orientation with missing edges extends to a tournament.
    pairs=list(combinations(range(q),2))
    bound=(1<<q)-1-q+q-1
    best=0
    for code in range(1<<len(pairs)):
        deg=[0]*q
        for j,pair in enumerate(pairs):
            deg[pair[code>>j&1]]+=1
        assert sum(1<<d for d in deg)<1<<q
        savings=sum(min((1<<d), (1<<(q-1))-1) for d in deg)
        best=max(best,savings)
    assert best==bound
    print(f'q={q} tournaments={1<<len(pairs)} max_ignored_bound={best}')

if __name__=='__main__':
    for q in range(2,6):
        check_graph_bound(q)
        for k in range(q):check(q,k)
    # The lift to arbitrary q is proved algebraically. Also build six-question matrices.
    p=build(6,4)
    assert check_matrices(p)
    c=[support(r).bit_count() for r in p[-2]]
    assert c==[31,46,54,58,60,62]
    print('q=6 lift check (matrix and dependencies only)', c, sum(c))
    print('PASS')
