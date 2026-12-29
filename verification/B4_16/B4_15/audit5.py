"""Independent truth-table check of q5.json, Python 3.10+, no dependencies.
One bit for each of the 32768 low vectors, for every one of the 32768 high vectors.
Does not import verify.py and does not assume the priority compression for low variables.
"""
import json
from pathlib import Path
if not __debug__:raise SystemExit("Run without -O")

d=json.loads(Path(__file__).with_name('q5.json').read_text())
assert d['q']==5 and d['m']==9 and len(d['rows'])==4
D=d['hit_masks']
assert D==[3,0,0,12,136,36,0,0,0,260,0,18,8,66,6,1]
P=[j for j,v in enumerate(D) if v==0]
assert len(P)==6
M=1<<15
ALL=(1<<M)-1
# Coordinate truth table via alternating blocks of 0's and 1's.
L=[(ALL//((1<<(1<<i))+1))<<(1<<i) for i in range(15)]
compiled=[]
for i,r in enumerate(d['rows']):
    terms=[]
    for a,b,c,e in r['terms']:
        assert 0<=a<512 and 0<=b<512 and 0<=c<M and 0<=e<M
        mask=ALL
        for l,col in enumerate(L):
            if c>>l&1:mask&=col
            if e>>l&1:mask&=~col
        terms.append((a,b,mask))
    compiled.append((r['flip'],terms))

def truth(h):
    u=h>>9
    if u:
        j=P[(u&-u).bit_length()-1]
        return [ALL if j>>i&1 else 0 for i in range(4)]
    out=[]
    for inv,terms in compiled:
        y=0
        for a,b,mask in terms:
            if h&a==a and not h&b:y|=mask
        out.append(y^ALL if inv else y)
    return out

volumes=[0]*32
sensitive=[0]*4
for h in range(M):
    yy=truth(h)
    for col,y in enumerate(yy):
        if y==0 or y==ALL:continue
        for i,l in enumerate(L):
            if ((y>>(1<<i))^y)&~l:sensitive[col]|=1<<(15+i)
    for i in range(15):
        if h>>i&1:continue
        zz=truth(h|(1<<i))
        for j in range(4):
            if yy[j]!=zz[j]:sensitive[j]|=1<<i
    # Exact disjoint partition into labels by the four returned bits.
    parts=[ALL]
    for y in yy:
        parts=[z&~y for z in parts]+[z&y for z in parts]
    assert sum(v.bit_count() for v in parts)==M
    for j,v in enumerate(parts):
        if not v:continue
        if not h:
            t=sum(((j>>i)&1)<<(3-i) for i in range(4))
            assert v==((1<<(1<<t))-(1<<(1<<(t-1))) if t else 1)
        elif D[j]:
            assert (D[j]&h).bit_count()==1
        else:
            assert h>>(9+P.index(j))&1
        volumes[j+(16 if h else 0)]+=v.bit_count()

assert sum(volumes)==1<<30 and volumes[0]==1 and all(volumes)
counts=[15]+[v.bit_count() for v in sensitive]
assert counts==[15,22,26,28,29]
assert all(sensitive[i]==((1<<15)-1-(1<<i))|(((1<<15)-(1<<((1<<(3-i))-1)))<<15) for i in range(4))
print('Complete q=5 truth table. Source vectors =', sum(volumes))
print('Counts for labels 0..31 =',volumes)
print('Dependencies =',counts,'sum =',sum(counts))
print('PASS')
