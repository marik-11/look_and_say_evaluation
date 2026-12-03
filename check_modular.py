import sys

import audioactive as base
import lengths

P = (1 << 61) - 1


def matmul(a, b):
    cols = list(zip(*b))
    return [[sum(map(int.__mul__, row, col)) % P for col in cols] for row in a]


def residues(n):
    m = [[0] * base.N for _ in range(base.N)]
    for x, ch in enumerate(base.CHILDREN):
        for c in ch:
            m[x][c] += 1
    res = None
    e = n - 1
    while e:
        if e & 1:
            res = m if res is None else matmul(res, m)
        e >>= 1
        if e:
            m = matmul(m, m)
    row = res[0]
    out = []
    for j in ('1', '2', '3'):
        out.append(sum(row[c] * base.ATOMS[c].count(j) for c in range(base.N)) % P)
    return sum(out) % P, tuple(out)


for n in map(int, sys.argv[1:]):
    ref_len, ref_counts = residues(n)
    got_len = lengths.length(n) % P
    got_counts = tuple(v % P for v in lengths.counts(n))
    print(n, ref_len, got_len == ref_len, got_counts == ref_counts, flush=True)
