"""Standard library only. No imports from the construction or BDD code."""
import json
from pathlib import Path

DATA = Path(__file__).resolve().parent / 'B4_16'
if not __debug__:
    raise SystemExit("Use ordinary Python with assertions enabled")


def small(q):
    t = json.loads((DATA / 'B4_15' / f'q{q}.json').read_text())
    n, m = 2**(q-1), t['m']
    assert t['q'] == q and len(t['hit_masks']) == n
    ordinary = [j for j, mask in enumerate(t['hit_masks']) if not mask]
    assert m + len(ordinary) == n-1
    # High source order here is ordinary, then core. Low indices decrease.
    def low(mask):
        return sum(1 << (2*n-2-j) for j in range(1,n) if mask >> (j-1) & 1)

    def core(mask):
        assert 0 <= mask < 2**m
        return mask << len(ordinary)

    w = {n+j: core(mask) if mask else 1 << ordinary.index(j)
         for j,mask in enumerate(t['hit_masks'])}
    for j in range(1,n):
        w[int(format(j, f'0{q-1}b')[::-1],2)] = low(1 << (j-1))
    rows = [[(1 << j,0) for j in range(n-1)]]
    flips = [0]
    for h, info in enumerate(t['rows']):
        f = info['flip']
        flips.append(f)
        terms = [(1 << i, (1 << i)-1) for i,j in enumerate(ordinary) if (j>>h & 1)^f]
        for a,b,c,e in info['terms']:
            assert 0 <= c < 2**(n-1) and 0 <= e < 2**(n-1)
            terms.append((core(a)|low(c),core(b)|low(e)|((1 << len(ordinary))-1)))
        rows.append(terms)
    return 2*n-2, w, rows, flips


def big(d):
    t = json.loads((DATA / f'q6-d{d}.json').read_text())
    assert (t['q'],t['g'],t['d']) == (6,63-d,d)
    return t['g'], {int(j):v for j,v in t['witness'].items()}, t['rows'], t.get('flips',[0]*6)


def reduce_row(row, pos, neg):
    # Discard contradicted terms. An empty surviving term forces true.
    out = []
    for p,z in row:
        if p&neg or z&pos:
            continue
        a,b = p & ~pos, z & ~neg
        if not (a|b):
            return [(0,0)]
        out.append((a,b))
    return out


def can_be_false(row):
    if not row:
        return True
    p,z = row[0]
    if not (p|z):
        return False
    bit = (p|z) & -(p|z)
    return any(can_be_false(reduce_row(row, b, bit-b)) for b in (0,bit))


def essential(row, bit):
    # A flip must destroy some satisfied term and leave no term true.
    for p,z in row:
        if (p|z)&bit and can_be_false(reduce_row(row, p^bit, z^bit)):
            return True
    return False


def verify(q, plan, terms, dep):
    g,w,rows,flips = plan
    assert len(rows)==len(flips)==q and all(f in (0,1) for f in flips)
    assert set(w)==set(range(1,2**q))
    assert all(0 < m < 2**g and m.bit_count() in (1,2) for m in w.values())
    assert all(0 <= p < 2**g and 0 <= z < 2**g and not p&z for row in rows for p,z in row)
    assert max(map(len,rows)) <= g and list(map(len,rows))==terms
    sizes = [sum(essential(r,1<<i) for i in range(g)) for r in rows]
    assert sizes == dep, sizes
    weights = [1<<(q-1)] + [1<<i for i in range(q-1)]
    counts = [0]*(1<<q)
    leaves = 0

    def branch(rs, pos, neg):
        nonlocal leaves
        # Split only on variables in residual, nonconstant formulas.
        live = [a|b for r in rs for a,b in r if a|b]
        if live:
            bit = min(t & -t for t in live)
            for b in (0,bit):
                branch([reduce_row(r,b,bit-b) for r in rs], pos|b, neg|(bit-b))
            return
        code = sum(v for v,f,r in zip(weights,flips,rs) if bool(r)^f)
        if code:
            assert w[code] & ~(pos|neg) == 0 and (w[code]&pos).bit_count()==1
        else:
            assert neg == (1<<g)-1
        counts[code] += 1 << (g-(pos|neg).bit_count())
        leaves += 1

    branch(rows,0,0)
    assert min(counts)>0 and sum(counts)==1<<g and counts[0]==1
    print(f'g={g}, {leaves} terminal cubes, volume={sum(counts)}, terms={terms}, supports={sizes}, cost={sum(sizes)}',flush=True)


if __name__=='__main__':
    for q,terms,sizes in [(2,[1,1],[1,1]),(3,[3,4,4],[3,4,5]),
                          (4,[7,9,11,14],[7,10,12,13]),(5,[15,18,21,27,27],[15,22,26,28,29])]:
        verify(q,small(q),terms,sizes)
    verify(6,big(1),[31]+[41]*5,[31,46,54,58,60,61])
    verify(6,big(2),[30,35,42,54,55,48],[30,44,52,56,58,60])
