"""Supplementary finite challenges, independent of the general proofs."""
import json
from itertools import product
from pathlib import Path

BASE = Path(__file__).resolve().parent / 'B4_16'


def slices(g, K):
    """Normalized two-bit maps on one fixed receiver slice."""
    r = (K + 1).bit_length() - 1
    inputs = range(1, 1 << g)

    def feasible(m):
        cell = [x for x in inputs if m >> x & 1]
        return any(all(x & t for x in cell) and
                   len({x & t for x in cell}) <= K for t in inputs)

    witness = [feasible(m) for m in range(1 << (1 << g))]
    count, minima = 0, {}
    for a in product(range(1, 4), repeat=len(inputs)):
        b = (0,) + a
        if not all(witness[sum(1 << x for x in inputs if b[x] == c)]
                   for c in (1, 2, 3)):
            continue
        count += 1
        deps = [{i for i in range(g)
                 if any((b[x] ^ b[x ^ (1 << i)]) & bit for x in inputs)}
                for bit in (1, 2)]
        p = sum(len(deps[j] - deps[1-j]) == r for j in (0, 1))
        cost = sum(map(len, deps))
        minima[p] = min(cost, minima.get(p, cost))
    print('g, K, accepted, minimum by exact full-block count:', g, K, count, minima)
    return count, minima


def packing(k):
    """Count all original images and check differences before translation."""
    rho = k.bit_length()
    v, w = 1 << rho, 2 << rho
    power = (k & (k - 1)) == 0
    addresses = list(range(k - 2)) + [k, k + 1] if power else list(range(k))
    order = [0] + addresses[2:] + [1]
    p = [a if a != 3 else a ^ w for a in order] + [v]
    pairs = [(p[i] ^ w ^ ((i % 2)*v), p[i+1] ^ w ^ ((i % 2)*v))
             for i in range(k)]
    if k % 2 == 0:
        b = k - 2 if power else k
        pairs[-1] = (w ^ b, w ^ (b+1) ^ v)
    assert all((x ^ y) == (p[i] ^ p[i+1]) for i, (x, y) in enumerate(pairs))
    images = {p[i] ^ a for i in range(k) for a in (0, v)}
    for pair in pairs:
        images.update(pair)
    assert len(images) == 4*k and max(images) < 1 << (rho + 2)


def mixed():
    """One low representative per maximum t. All cycle and ordinary hits off."""
    new = json.loads((BASE / 'q6-d2.json').read_text(encoding='utf-8'))
    old = json.loads((BASE / 'B4_15/q5.json').read_text(encoding='utf-8'))
    for x, t in product(range(512), range(32)):
        y = (x << 21) | (0 if t == 0 else 1 << (61-t))
        observed = sum(1 << i for i, row in enumerate(new['rows'][1:])
                       if any(y & p == p and not y & z for p, z in row)
                       ^ new['flips'][1+i])
        low = 0 if t < 2 else 1 << ((t >> 1) - 1)
        label = sum(1 << i for i, row in enumerate(old['rows'])
                    if any(x & a == a and not x & b and low & c == c
                           and not low & e for a, b, c, e in row['terms'])
                    ^ row['flip'])
        expected = (label or 16) if x else (label | ((t % 2) << 4))
        assert observed == expected, (x, t, observed, expected)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    assert slices(2, 2) == (24, {0: 4, 1: 3, 2: 2})
    assert slices(3, 2) == (720, {0: 6, 1: 5})
    assert slices(3, 3) == (1992, {0: 4, 1: 3})
    assert slices(3, 6) == (2184, {0: 4, 1: 3})
    for k in range(6, 1025):
        packing(k)
    print('Label image tests passed for 6 <= k <= 1024.')
    mixed()
    print('Mixed core and defaults passed all 16384 representative cases.')
