"""Reproduce the computational claims shipped with this preprint."""
from pathlib import Path
from subprocess import run, check_output
import sys
from itertools import product
if not __debug__ or sys.version_info < (3, 10):
    raise SystemExit("Use Python 3.10 or later without -O.")
base = Path(__file__).resolve().parent / "verification"

def replay(directory, program, expected):
    data = check_output([sys.executable, "-B", program], cwd=directory)
    if data.splitlines() != (directory/expected).read_bytes().splitlines():
        print(data.decode(errors="replace"))
        raise SystemExit(f"Unexpected output for {directory.name}/{program}")
    print(f"{directory.name}/{program} matches {expected}", flush=True)

p=base/"B4_16"
v=p/"B4_15"
replay(v/"B4_14","verify.py","results.txt")
replay(v,"verify.py","results.txt")
replay(v,"audit5.py","audit5.txt")
replay(p,"verify.py","results.txt")
replay(p,"mixed.py","mixed-results.txt")
from math import comb
def deficit(k):
    return min(2**(k-k.bit_length()-2), (2**k-1)//comb(k,2))
assert [deficit(k) for k in range(5,13)] == [1,2,4,4,8,16,32,62]
def bound(q,d):
    g=2**q-1-d
    return (q-1)*g-q*(d-1)
assert [bound(q,1) for q in range(2,7)]==[2,12,42,120,310]
assert bound(6,2)==299
assert sum([30,44,52,56,58,60])==300
run([sys.executable,"-B","check_exports.py"],cwd=p,check=True)
run([sys.executable,"-B","independent.py"],cwd=base,check=True)
run([sys.executable,"-B","stress.py"],cwd=base,check=True)
print("Below capacity checks PASS. The 61-source optimum is unresolved.")
