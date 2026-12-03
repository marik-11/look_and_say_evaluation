import audioactive as base


def term_direct(n):
    s = '1'
    for _ in range(n - 1):
        s = base.decay(s)
    return s


def counts_direct(n):
    s = term_direct(n)
    return len(s), (s.count('1'), s.count('2'), s.count('3'))


def counts_vector(n):
    cnt = [0] * base.N
    cnt[0] = 1
    for _ in range(n - 1):
        nxt = [0] * base.N
        for x, v in enumerate(cnt):
            if v:
                for c in base.CHILDREN[x]:
                    nxt[c] += v
        cnt = nxt
    tri = tuple(sum(v * a.count(str(j)) for v, a in zip(cnt, base.ATOMS)) for j in (1, 2, 3))
    return sum(tri), tri


def _matmul(a, b):
    cols = list(zip(*b))
    return [[sum(map(int.__mul__, row, col)) for col in cols] for row in a]


def length_matrix(n):
    m = [[0] * base.N for _ in range(base.N)]
    for x, ch in enumerate(base.CHILDREN):
        for c in ch:
            m[x][c] += 1
    res = None
    e = n - 1
    while e:
        if e & 1:
            res = m if res is None else _matmul(res, m)
        e >>= 1
        if e:
            m = _matmul(m, m)
    if res is None:
        return 1
    return sum(res[0][c] * len(base.ATOMS[c]) for c in range(base.N))


def _kron_mul(a, b, r):
    bits = max(x.bit_length() for x in a) + max(x.bit_length() for x in b) + r.bit_length() + 2
    nb = bits // 8 + 1

    def pack(v):
        pos = b''.join([max(x, 0).to_bytes(nb, 'little') for x in v])
        neg = b''.join([max(-x, 0).to_bytes(nb, 'little') for x in v])
        return int.from_bytes(pos, 'little') - int.from_bytes(neg, 'little')

    count = 2 * r - 1
    shift = int.from_bytes((b'\x00' * (nb - 1) + b'\x80') * count, 'little')
    raw = (pack(a) * pack(b) + shift).to_bytes(nb * count, 'little')
    half = 1 << (8 * nb - 1)
    return [int.from_bytes(raw[i * nb:(i + 1) * nb], 'little') - half for i in range(count)]


def length_fiduccia(n):
    q = base.REC['length']
    seq = base.SEQ['length']
    r = len(q)
    d = n - 1
    if d < len(seq):
        return seq[d]

    def mulmod(a, b):
        p = _kron_mul(a, b, r)
        for k in range(2 * r - 2, r - 1, -1):
            v = p[k]
            if v:
                for i in range(r):
                    p[k - 1 - i] += q[i] * v
        return p[:r]

    res = [1] + [0] * (r - 1)
    pw = [0, 1] + [0] * (r - 2)
    e = d
    while e:
        if e & 1:
            res = mulmod(res, pw)
        e >>= 1
        if e:
            pw = mulmod(pw, pw)
    return sum(c * seq[i] for i, c in enumerate(res))
