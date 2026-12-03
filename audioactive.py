from itertools import groupby


def decay(s):
    return ''.join(str(len(list(g))) + k for k, g in groupby(s))


def _stable(c, y, depth=90, cap=64):
    p = y
    whole = True
    for _ in range(depth):
        if p[0] == c:
            return False
        if not whole:
            j = len(p) - 1
            while j > 0 and p[j - 1] == p[-1]:
                j -= 1
            p = p[:j]
        p = decay(p)
        if len(p) > cap:
            p = p[:cap]
            whole = False
    return True


def _split(s):
    cuts = [0] + [i for i in range(1, len(s)) if s[i - 1] != s[i] and _stable(s[i - 1], s[i:])] + [len(s)]
    return [s[a:b] for a, b in zip(cuts, cuts[1:])]


def _build():
    sigma = {}
    stack = ['1']
    while stack:
        a = stack.pop()
        if a not in sigma:
            sigma[a] = _split(decay(a))
            stack.extend(sigma[a])
    atoms = list(sigma)
    index = {a: i for i, a in enumerate(atoms)}
    return atoms, [tuple(index[p] for p in sigma[a]) for a in atoms]


ATOMS, CHILDREN = _build()
N = len(ATOMS)
EDGES = sum(map(len, CHILDREN))
_LEN = [[len(a) for a in ATOMS]]


def verify():
    for a, ch in zip(ATOMS, CHILDREN):
        if decay(a) != ''.join(ATOMS[c] for c in ch):
            return False
    pairs = set()
    for ch in CHILDREN:
        pairs.update(zip(ch, ch[1:]))
    todo = list(pairs)
    while todo:
        x, y = todo.pop()
        z = (CHILDREN[x][-1], CHILDREN[y][0])
        if z not in pairs:
            pairs.add(z)
            todo.append(z)
    return all(ATOMS[x][-1] != ATOMS[y][0] for x, y in pairs)


def lens(d):
    while len(_LEN) <= d:
        prev = _LEN[-1]
        _LEN.append([sum([prev[c] for c in ch]) for ch in CHILDREN])
    return _LEN


def _bm(s, p):
    C, B, L, m, b = [1], [1], 0, 1, 1
    for n in range(len(s)):
        d = s[n]
        for i in range(1, L + 1):
            d = (d + C[i] * s[n - i]) % p
        if d == 0:
            m += 1
            continue
        coef = d * pow(b, -1, p) % p
        T = C[:]
        C = C + [0] * (len(B) + m - len(C))
        for i, v in enumerate(B):
            C[i + m] = (C[i + m] - coef * v) % p
        if 2 * L <= n:
            L, B, b, m = n + 1 - L, T, d, 1
        else:
            m += 1
    C = C + [0] * (L + 1 - len(C))
    return [-(c if c <= p // 2 else c - p) for c in C[1:L + 1]]


PRIME = (1 << 61) - 1
TERMS = 420


def _sequences():
    rows = [[(a.count('1'), a.count('2'), a.count('3')) for a in ATOMS]]
    for _ in range(TERMS - 1):
        prev = rows[-1]
        rows.append([tuple(sum(prev[c][j] for c in ch) for j in range(3)) for ch in CHILDREN])
    return {
        'length': [sum(rows[d][0]) for d in range(TERMS)],
        1: [rows[d][0][0] for d in range(TERMS)],
        2: [rows[d][0][1] for d in range(TERMS)],
        3: [rows[d][0][2] for d in range(TERMS)],
    }


SEQ = _sequences()
REC = {key: _bm(seq, PRIME) for key, seq in SEQ.items()}


def recurrence_holds(key):
    q, seq = REC[key], SEQ[key]
    r = len(q)
    return all(seq[n] == sum(q[i] * seq[n - 1 - i] for i in range(r)) for n in range(r, TERMS))
