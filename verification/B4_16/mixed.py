"""q=6, d=2. Independent upper bound by composing one ring with B.4.15 q5."""
import json
from pathlib import Path
from ring import reverse
from verify import BDD
from B4_15.verify import check_matrices

def mixed():
    d=json.loads(Path(__file__).with_name('B4_15').joinpath('q5.json').read_text())
    m=61
    perm=[0,2,1,3,4]
    s=7
    C=[7,6,2,0,8]
    D=[20,18,28,19,1]
    def c(i,b):
        return C[i]^(31*b)
    def e(i,b):
        h=perm[i]
        return D[i]^((b^(s>>h&1))<<h)
    S={c(i,b) for i in range(5) for b in range(2)}
    S.update(e(i,b) for i in range(5) for b in range(2))
    old={j if j else 16:w for j,w in enumerate(d['hit_masks']) if w}
    assert len(S)==20 and len(old)==10 and not S&set(old)
    free=sorted(set(range(32))-S-set(old))
    pool=iter(1<<i for i in range(m))
    P=[(j,next(pool)) for j in free]
    A=[0]+[next(pool) for _ in range(4)]+[0]
    Z=[(i,b,next(pool)) for i in range(5) for b in range(2)]
    X=[next(pool) for _ in range(5)]
    Y=[next(pool) for _ in range(9)]
    L={t:next(pool) for t in range(31,0,-1)}
    assert next(pool,None) is None
    W={32+j:y for j,y in P}
    for i,b,z in Z:
        W[32+c(i,b)]=X[i]|A[i+b]
        W[32+e(i,b)]=X[i]|z
    W.update({32+j:w<<21 for j,w in old.items()})
    W.update({reverse(t,5):l for t,l in L.items()})
    assert set(W)==set(range(1,64))
    rows=[[(1<<i,0) for i in range(30)]]
    flips=[0,1,1,1,1,0]
    for h in range(5):
        r=perm.index(h)
        ts=[]
        prev=0
        def out(j):
            return (j>>h&1)^flips[h+1]
        for j,y in P:
            if out(j):ts.append((y,prev))
            prev|=y
        for i in range(5):
            for j in range(i+1,5):
                pos=A[i+1]|A[j]
                neg=prev|sum(A[:i+1])|sum(A[j+1:])
                x=X[j] if i<=r<j else X[i]
                if (r<i)^out(s):pos|=x
                else:neg|=x
                ts.append((pos,neg))
        prev|=sum(A)
        for i,b,z in Z:
            lo,hi=out(e(i,b)),out(c(i,b))
            if lo and hi:ts.append((z,prev))
            elif lo:ts.append((z,prev|X[i]))
            elif hi:ts.append((z|X[i],prev))
            prev|=z
        for i,x in enumerate(X):
            if i==r:continue
            if out(D[i]):ts.append((x,prev))
            prev|=x
        if h<4:
            assert d['rows'][h]['flip']==flips[h+1]
            for a,b,pos,neg in d['rows'][h]['terms']:
                z=prev|(b<<21)|sum(l for t,l in L.items() if t>=2 and (neg>>((t>>1)-1))&1)
                if pos:
                    u=pos.bit_length()
                    for t in [2*u,2*u+1]:
                        ts.append(((a<<21)|L[t],z))
                else:
                    ts.append((a<<21,z))
        else:
            # On Y!=0, output 1 exactly when the old core chooses local label 0.
            # Low bit 9 in a zero-mask means the maximum low index must be below 16.
            for a,b in [(82,261),(421,66),(446,1),(66,389),(130,285),(34,285),(9,1010),(1,1014)]:
                z=prev|((b&511)<<21)
                if b&512:z|=sum(L[t] for t in range(16,32))
                ts.append((a<<21,z))
            prev|=sum(Y)
            for t,y in L.items():
                if t&1:ts.append((y,prev))
                prev|=y
        assert len(ts)<=m and all(not a&b and max(a,b)<1<<m for a,b in ts)
        rows.append(ts)
    return m,32,0,[],W,rows,flips

def verify():
    plan=mixed()
    g,n,_,_,W,rows,flips=plan
    b=BDD(g)
    fs=[b.from_terms(row) for row in rows]
    dep=[len(b.support(f)) for f in fs]
    print('q=6 d=2 matrix dimensions',check_matrices(plan))
    print('terms',list(map(len,rows)),'dependencies',dep,'cost',sum(dep))
    assert dep==[30,44,52,56,58,60]
    total=0
    for code in range(64):
        cell=1
        for f,weight,flip in zip(fs,[32,1,2,4,8,16],flips,strict=True):
            cell=b.both(cell,f if bool(weight&code)^flip else b.invert(f))
        assert cell!=0
        total+=b.count(cell)
        if code==0:
            assert cell==b.from_terms([(0,(1<<g)-1)])
        else:
            assert W[code].bit_count() in (1,2)
            assert b.both(cell,b.invert(b.parity(W[code])))==0
    assert total==1<<61
    print('64 nonempty labels, exact BDD volume=2^61')
    print('PASS (upper bound only)')

if __name__=='__main__':verify()
