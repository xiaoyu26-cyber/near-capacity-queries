"""Tests of B.4.14. Python 3.10+, standard library. Run without -O."""
from collections import defaultdict
from itertools import product
if not __debug__: raise SystemExit("Run without -O")

def groups(g,q,r,p):
    # Physical sources 0..p*r-1 are private. The high p bits label them.
    k=q-p
    left=g-p*r
    order=[]
    for suffix in range(1,(1<<k)):
        for hi in range(1<<p):
            count=min(r,left)
            if count:
                mask=((1<<count)-1)<<(g-left)
                order.append(((hi<<k)|suffix,mask))
                left-=count
    assert left==0 and sum(mask for _,mask in order)==(1<<g)-(1<<(p*r))
    return order[::-1]

def plan(g,q,r,p):
    blocks=groups(g,q,r,p)
    private=[((1<<r)-1)<<(r*j) for j in range(p)]
    def answer(x):
        for code,mask in blocks:
            if x&mask: return code
        return sum(1<<(q-p+j) for j,mask in enumerate(private) if x&mask)
    # An OR of conjunctions, represented by (one required input, zero mask).
    conditions=[]
    for j in range(q):
        prev=0
        tests={}
        for code,mask in blocks:
            if (code>>j)&1:
                for i in range(g):
                    if (mask>>i)&1: tests[i]=prev
            prev|=mask
        if j>=q-p:
            for i in range(g):
                if (private[j-q+p]>>i)&1: tests[i]=prev
        conditions.append(tests)
    return answer,conditions

def code_table(g,q,r,p):
    answer,tests=plan(g,q,r,p)
    vals=[answer(x) for x in range(1<<g)]
    assert vals[0]==0 and all(vals[1:])
    leaves=defaultdict(list)
    for x,o in enumerate(vals):
        direct=sum(1<<j for j,row in enumerate(tests)
                   if any((x>>i)&1 and not (x&mask) for i,mask in row.items()))
        assert o==direct
        leaves[o].append(x)
    for code,xs in leaves.items():
        if not code: continue
        # Intersecting a single nonempty group suffices for the success condition.
        if code & ((1<<(q-p))-1):
            witness=dict(groups(g,q,r,p))[code]
        else:
            j=(code&-code).bit_length()-1-(q-p)
            witness=((1<<r)-1)<<(r*j)
        images={x&witness for x in xs}
        assert 0 not in images and len(images)<=(1<<r)-1
    affected=[0]*g
    for i in range(g):
        for x in range(1<<g):
            affected[i]|=vals[x]^vals[x^(1<<i)]
    assert all(affected)
    exclusive=[affected.count(1<<j) for j in range(q)]
    assert max(exclusive)<=r and exclusive.count(r)>=p
    observed=[sum((u>>j)&1 for u in affected) for j in range(q)]
    if p and g==r*((1<<q)-(1<<p)+p):
        assert sum(observed)==r*((q-1)*(1<<q)-(p-1)*(1<<p)+p)
        assert observed[q-p:]==[g-(p-1)*r]*p
    if p==0:
        assert observed==[g-r*((1<<j)-1) for j in range(q)]
    return vals

def direct_matrix(g,q,r,p):
    # Build a literal rectangle generator test as in B.4.6, Section 5.
    # Bit 1 means a hit. Candidate columns use sigma=0 for that event.
    expected=code_table(g,q,r,p)
    _,conditions=plan(g,q,r,p)
    n=3*g
    markers=[(j,(1<<g)-1) for j in range(g,n)]+[(j,1<<i) for j in range(g) for i in range(g,n)]
    l=n+len(markers)
    U=(1<<l)-1
    F=((1<<(2*n))-1)<<l
    W=[(1<<i)|sum(1<<(n+t) for t,(j,P) in enumerate(markers) if j==i) for i in range(n)]
    spill=[sum(1<<(n+t) for t,(j,P) in enumerate(markers) if P>>i&1) for i in range(n)]
    a=[W[i]|(1<<(l+2*i+b))|(spill[i] if b==0 else 0) for i in range(n) for b in (0,1)]
    R=[(U^W[i])|F|(1<<(l+2*n+i)) for i in range(n)]
    base=[(1<<i)|(1<<(n+i)) for i in range(n)]+[1<<(2*n+j) for j in range(2*n)]
    def rectangles(cols,rights):
        out=[0]*(4*n)
        for t in rights:
            idx=[j for j in range(len(cols)) if t>>j&1]
            meet=-1
            for j in idx: meet &= cols[j]
            block=0
            for v in a+R:
                if v&meet==v: block|=v
            for j in idx: out[j]|=block
        return out
    for b,tests in enumerate(conditions):
        guards=[]
        for j in range(n):
            for val in (0,1):
                mask=0
                for i,zeros in tests.items():
                    if (i==j and val==1) or (zeros>>j&1 and val==0):continue
                    mask|=a[2*i]
                guards.append(mask)
        assert all(guards[2*j]==guards[2*j+1] for j in range(g,n))
        cols=[R[g]|(1<<n)]*n+[R[g]]*n+guards
        fixed=rectangles(cols,base)
        for x in range(1<<g):
            right=((1<<n)-1)|sum(1<<(2*n+2*i+(1-((x>>i)&1))) for i in range(n))
            extra=rectangles(cols,[right])
            bit=int(all(u|v==z for u,v,z in zip(fixed,extra,cols)))
            assert bit==expected[x]>>b&1

def barrier(p,r):
    # For H != 0 suppose all external answers are zero. Enumerate every
    # nonempty forced set and all choices on the non-forced private blocks.
    # Compress H to one extra coordinate. Every nonzero component of H
    # is identical across the second family, so its support size is immaterial.
    g=p*r
    row=(1<<r)-1
    total=0
    for mask in range(1,1<<p):
        zero=[x for x in range(1<<g)
              if sum((1<<j) for j in range(p) if (x>>(r*j))&row)==mask]
        varies=sum(row<<(j*r) for j in range(p) if mask>>j&1)
        free=[x for x in range(1<<g) if x&~varies==0]
        for other in range(1<<g):
            if other&varies:continue
            fixed=[(1<<g)|x|other for x in free]
            total+=1
            for witness in range(1,1<<(g+1)):
                images={x&witness for x in zero+fixed}
                assert 0 in images or len(images)>=(1<<(r+1))-1
    return total

def count_by_patterns(g,q,r,p):
    # Determine all essential coordinates without iterating 2^30 strings.
    # A source in an external block influences its own output code bits,
    # any bit in a later block, and any fallback private output bit.
    reached=((1<<p)-1)<<(q-p)
    deps=[1<<(q-p+j) for j in range(p) for _ in range(r)]
    for code,mask in reversed(groups(g,q,r,p)):
        reached |= code
        deps.extend([reached]*mask.bit_count())
    assert len(deps)==g
    return sorted(sum((d>>j)&1 for d in deps) for j in range(q)),sum(d.bit_count()==1 for d in deps)

if __name__=="__main__":
    checks=values=0
    for q in range(2,5):
        for r in range(1,5):
            for g in range(r*((1<<(q-1))-1)+1,min(15,r*((1<<q)-1))+1):
                for p in range(q+1):
                    if p*r<=g<=r*((1<<q)-(1<<p)+p):
                        code_table(g,q,r,p)
                        checks+=1
                        values+=1<<g
    print("Exhaustive source inputs per constructed plan:",checks,"plans,",values,"inputs in total")
    samples=[(3,2,1,1),(4,2,2,2),(5,2,2,1),(4,3,1,2),(5,3,1,2),(6,3,1,2),(7,3,1,1),(8,3,2,2)]
    for args in samples: direct_matrix(*args)
    print("Literal matrix tests:",len(samples),"plans,",sum(q*(1<<g) for g,q,r,p in samples),"answer bits")
    print("Forced-set cases:",sum(barrier(p,r) for r,pmax in [(1,6),(2,3),(3,2)] for p in range(1,pmax+1)))
    for g,p,expected in [(31,1,([16,24,28,30,31],1)),(30,0,([15,23,27,29,30],1)),(30,2,([16,24,28,29,29],2))]:
        observed=count_by_patterns(g,5,1,p)
        assert observed==expected
        print("Five questions:",g,"sources,",observed[0],"cost",sum(observed[0]),"private",observed[1])
    print("PASS")
