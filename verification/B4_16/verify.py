"""Exact verification of finite instances. Run python -B verify.py. No third-party package."""
import sys
from itertools import combinations
from functools import lru_cache
from random import Random
from pathlib import Path
from ring import build,capacity,direct,evaluate,labels,reverse
from B4_15.verify import check_matrices

if not __debug__:raise SystemExit('Run without -O')
sys.setrecursionlimit(20000)

class BDD:
    """Reduced ordered binary decision diagrams, with shared canonical node IDs."""
    def __init__(self,g):
        self.g=g
        self.nodes=[(g,0,0),(g,1,1)]
        self.index={}
        self.neg={0:1,1:0}
        self.conj={}
    def node(self,i,a,b):
        if a==b:return a
        assert i<self.nodes[a][0] and i<self.nodes[b][0]
        key=i,a,b
        if key not in self.index:
            self.index[key]=len(self.nodes)
            self.nodes.append(key)
        return self.index[key]
    def var(self,i):
        return self.node(i,0,1)
    def invert(self,x):
        if x not in self.neg:
            i,a,b=self.nodes[x]
            y=self.node(i,self.invert(a),self.invert(b))
            self.neg[x]=y
            self.neg[y]=x
        return self.neg[x]
    def both(self,x,y):
        if x==y or y==1:return x
        if x==1:return y
        if not x or not y:return 0
        if x>y:x,y=y,x
        key=x,y
        if key not in self.conj:
            i,a,b=self.nodes[x]
            j,c,d=self.nodes[y]
            if i<j:c=d=y
            if j<i:a=b=x
            self.conj[key]=self.node(min(i,j),self.both(a,c),self.both(b,d))
        return self.conj[key]
    def from_terms(self,terms):
        @lru_cache(None)
        def split(ts):
            if not ts:return 0
            if (0,0) in ts:return 1
            v=min((p|z)&-(p|z) for p,z in ts)
            left=split(frozenset((p,z&~v) for p,z in ts if not p&v))
            right=split(frozenset((p&~v,z) for p,z in ts if not z&v))
            return self.node(v.bit_length()-1,left,right)
        root=split(frozenset(terms))
        split.cache_clear()
        return root
    def support(self,x):
        seen=set()
        def walk(v):
            if v<2 or v in seen:return
            seen.add(v)
            _,a,b=self.nodes[v]
            walk(a)
            walk(b)
        walk(x)
        return {self.nodes[j][0] for j in seen}
    def count(self,root):
        @lru_cache(None)
        def below(v):
            if v<2:return v
            i,a,b=self.nodes[v]
            return sum(below(t)<<(self.nodes[t][0]-i-1) for t in (a,b))
        return below(root)<<self.nodes[root][0]
    def parity(self,mask):
        value=0
        while mask:
            j=mask.bit_length()-1
            value=self.node(j,value,self.invert(value))
            mask^=1<<j
        return value

def check(k,d,matrices=False):
    g,n,witness,rows,meta=plan=build(k,d)
    b=BDD(g)
    functions=[b.from_terms(row) for row in rows]
    dep=[len(b.support(x)) for x in functions]
    assert dep==[n-d]+[g-d+1-(1<<(k-1-i)) for i in range(k)]
    assert sum(dep)==k*g-(k+1)*(d-1)
    leaves={0:1}
    for bit,f in zip([n]+[1<<i for i in range(k)],functions,strict=True):
        nxt={}
        for code,cl in leaves.items():
            nxt[code]=b.both(cl,b.invert(f))
            nxt[code|bit]=b.both(cl,f)
        leaves=nxt
    assert leaves[0]==b.from_terms([(0,(1<<g)-1)])
    assert set(witness)==set(leaves)-{0}
    for label,w in witness.items():
        assert w.bit_count() in (1,2) and w<1<<g
        assert leaves[label]!=0
        assert b.both(leaves[label],b.invert(b.parity(w)))==0
    total=sum(b.count(cl) for cl in leaves.values())
    assert total==1<<g
    # Check dimension of the relation space independently of the construction.
    basis={}
    for y in witness.values():
        while y:
            j=y.bit_length()
            if j not in basis:
                basis[j]=y
                break
            y^=basis[j]
    assert len(basis)==g==len(witness)-d
    # Cross-check the simpler decision rule on sparse and dense input patterns.
    rng=Random(k*1024+d)
    data=[0,(1<<g)-1]+[1<<i for i in range(g)]
    if g<=125:data.extend((1<<i)|(1<<j) for i,j in combinations(range(g),2))
    for _ in range(1000):
        cut=rng.randrange(g)
        data.append(rng.getrandbits(g-cut)<<cut)
    for x in data:
        assert direct(plan,x)==evaluate(plan,x)
    if matrices:
        H,W=check_matrices((g,n,0,[],witness,rows,[0]*len(rows)))
        print(f'  matrix reconstruction {H} x {W} per question')
    print(f'  q={k+1} d={d} g={g} terms={len(rows[0])}/{len(rows[1])} dependencies={dep} C={sum(dep)}')
    print(f'  {len(leaves)} nonempty labels, exact BDD volume=2^{g}, rank={len(basis)}, direct checks={len(data)}')

def check_degrees(q):
    """Exhaust all orientations of all pairs for a fixed small q."""
    pairs=list(combinations(range(q),2))
    largest=0
    for code in range(1<<len(pairs)):
        deg=[0]*q
        for j,pair in enumerate(pairs):
            deg[pair[code>>j&1]]+=1
        if max(deg)<q-1:
            largest=max(largest,sum(1<<v for v in deg))
    assert largest==(1<<q)-1-(1<<(q-3))
    print('  q=%d orientations=%d best without full outdegree=%d'%(q,1<<len(pairs),largest))

if __name__=='__main__':
    print('Checking the graph inequality on all tournaments of orders 3 to 6')
    for q in range(3,7):check_degrees(q)
    print('Checking disjoint labels at the stated maximum for k=5,...,16')
    for k in range(5,17):labels(k,capacity(k))
    print('Verifying exact Boolean functions and their witnesses')
    for k,d in [(5,1),(6,1),(6,2),(7,1),(7,2),(7,3),(7,4),(8,4)]:
        check(k,d,matrices=(k,d) in ((5,1),(6,2)))
    print('PASS')
