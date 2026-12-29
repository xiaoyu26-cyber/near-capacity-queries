"""Construct simultaneous Boolean tests for the B.4.6 model. Python 3.10+.
Only integer masks and the standard library are used. Keep assertions enabled.
"""
from itertools import combinations
from math import comb

if not __debug__:
    raise SystemExit("Run without -O")

def reverse(t,k):
    return int(f'{t:0{k}b}'[::-1],2)

def capacity(k):
    assert k>=5
    n=1<<k
    return min(1<<(k-k.bit_length()-2), (n-1)//comb(k,2))

def labels(k,d):
    """C_i^b and D_i^b are assigned before translation. Return their shifts too."""
    assert k>=5 and 1<=d<=capacity(k)
    n=1<<k
    C=[(1<<i)-1 for i in range(k)]  # bit i is 0
    if k==5:
        D=[4,8,2,17,11]
        shifts=[0]
    else:
        # Encode addresses in the bottom r bits, v and w directly above.
        r=k.bit_length()
        v=1<<r
        w=2*v
        hole=k-2 if k&(k-1)==0 else k
        addresses=[0]+[a for a in range(2,k+2) if a not in (hole,hole+1)][:k-2]+[1]
        p=[a^(w if a==3 else 0) for a in addresses]+[v]
        columns=[p[i]^p[i+1] for i in range(k)]
        syndrome=[0]*n
        reps={}
        shifts=[]
        for t in range(n):
            if t:
                b=t&-t
                syndrome[t]=syndrome[t^b]^columns[b.bit_length()-1]
            reps.setdefault(syndrome[t],t)
            if not syndrome[t] and len(shifts)<d:shifts.append(t)
        assert len(reps)==4*(1<<r) and len(shifts)==d
        D=[]
        for i in range(k):
            y=p[i]^w^(v if i%2 else 0)
            if k%2==0 and i==k-1:y=hole^w
            u=reps[y]
            D.append(u&~(1<<i))
    base=[c for a in C for c in (a,a^(n-1))]+[c for i,a in enumerate(D) for c in (a,a^(1<<i))]
    assert len({c^s for c in base for s in shifts})==4*k*d
    return C,D,shifts

def build(k,d=1):
    """Return g, N, maps of nonzero labels to witnesses, DNF rows and variable groups.
    A term (one,zero) requires all 'one' bits set and all 'zero' bits clear.
    Source indices increase in the order P, then (A,Z,X) per ring, then descending L.
    """
    n=1<<k
    g=2*n-1-d
    C,D,shifts=labels(k,d)
    def c(i,b):return C[i]^((n-1)*b)
    def m(i,b):return D[i]^(b<<i)
    used={f(i,b)^s for s in shifts for i in range(k) for b in (0,1) for f in (c,m)}
    free=sorted(set(range(n))-used)
    assert len(free)==n-4*k*d
    pool=iter(1<<i for i in range(g))
    P=[(j,next(pool)) for j in free]
    groups=[]
    for s in shifts:
        A=[0]+[next(pool) for _ in range(k-1)]+[0]  # A_0=A_k=0
        Z=[(i,b,next(pool)) for i in range(k) for b in (0,1)]
        X=[next(pool) for _ in range(k)]
        groups.append((s,A,Z,X))
    L={t:next(pool) for t in range(n-1,0,-1)}
    assert next(pool,None) is None
    high=(1<<(n-d))-1
    W={reverse(t,k):b for t,b in L.items()}
    W.update({n+j:b for j,b in P})
    for s,A,Z,X in groups:
        for i,b,z in Z:
            W[n+(s^c(i,b))]=X[i]|A[i+b]
            W[n+(s^m(i,b))]=X[i]|z
    assert set(W)==set(range(1,2*n))
    assert all(w.bit_count() in (1,2) for w in W.values())
    rows=[[(1<<i,0) for i in range(n-d)]]
    for h in range(k):
        terms=[]
        prev=0
        for j,y in P:
            if j>>h&1:terms.append((y,prev))
            prev|=y
        for s,A,Z,X in groups:
            # First run start i+1, last occupied position j on A.
            # In the article the array is a_0,...,a_k with endpoints 0.
            for i,j in combinations(range(k),2):
                pos=A[i+1]|A[j]
                neg=prev|sum(A[:i+1])|sum(A[j+1:])
                # h<i gives x_i, i<=h<j gives NOT x_j, h>=j gives NOT x_i.
                literal=X[j] if i<=h<j else X[i]
                if (h<i)^bool(s>>h&1):pos|=literal
                else:neg|=literal
                terms.append((pos,neg))
            prev|=sum(A)
            for i,b,z in Z:
                d0=(m(i,b)^s)>>h&1
                d1=(c(i,b)^s)>>h&1
                if d0 and d1:terms.append((z,prev))
                elif d0:terms.append((z,prev|X[i]))
                elif d1:terms.append((z|X[i],prev))
                prev|=z
            for i,x in enumerate(X):
                if i==h:continue
                if (D[i]^s)>>h&1:terms.append((x,prev))
                prev|=x
        for t,y in L.items():
            if t>>(k-1-h)&1:terms.append((y,prev))
            prev|=y
        assert len(terms)==n+d*(comb(k,2)-1)<=g
        expected=high^sum(X[h] for _,_,_,X in groups)
        expected|=sum(y for t,y in L.items() if t>=1<<(k-1-h))
        union=0
        for pos,neg in terms:
            assert not pos&neg and not (pos|neg)&~expected
            union|=pos|neg
        assert union==expected
        rows.append(terms)
    return g,n,W,rows,(P,groups,L)

def direct(plan,x):
    """Readable high-level decision for an input, independent of the DNF rows."""
    g,n,W,rows,(P,groups,L)=plan
    k=n.bit_length()-1
    C=[(1<<i)-1 for i in range(k)]
    # Read D labels from their unique Z witnesses.
    zcodes={w:j-n for j,w in W.items() if j>=n}
    for j,y in P:
        if x&y:return n+j
    t=next((t for t,y in L.items() if x&y),0)
    word=reverse(t,k)
    for s,A,Z,X in reversed(groups):
        active=[j for j,a in enumerate(A) if x&a]
        if active:
            i=active[0]-1
            j=active[-1]
            u=i if bool(x&X[i])==bool(x&X[j]) else j
            b=int(not x&X[i]) if u==i else int(bool(x&X[j]))
            word=s^C[u]^(b*(n-1))
            continue
        leaf=next(((i,b,z) for i,b,z in Z if x&z),None)
        if leaf is not None:
            i,b,z=leaf
            word=(s^C[i]^(b*(n-1))) if x&X[i] else zcodes[z|X[i]]
            continue
        for i in reversed(range(k)):
            if x&X[i]:
                lab0=zcodes[X[i]|Z[2*i][2]]
                word=(lab0&~(1<<i))|(word&(1<<i))
    return word+(n if x&((1<<(g-n+1))-1) else 0)

def evaluate(plan,x):
    g,n,W,rows,_=plan
    assert 0<=x<1<<g
    return sum(n if h==0 else 1<<(h-1) for h,row in enumerate(rows)
               if any((x&p)==p and not x&z for p,z in row))

if __name__=='__main__':
    import argparse,json
    ap=argparse.ArgumentParser(description='Generate a B.4.16 certificate on stdout.')
    ap.add_argument('q',type=int,help='simultaneous questions, at least 6')
    ap.add_argument('d',type=int,nargs='?',default=1,help='missing sources')
    args=ap.parse_args()
    g,n,W,rows,_=build(args.q-1,args.d)
    print(json.dumps(dict(q=args.q,d=args.d,g=g,witness=W,rows=rows),indent=1))
