import mpmath

import audioactive as base
import lengths


def krylov():
    top = len(lengths._C) - 1
    poly = [1, -1] + [0] * 7
    full = [0] * (top + 9)
    c = lengths._C
    for i, ci in enumerate(c):
        for j, pj in enumerate([1, -1]):
            full[i + j] += ci * pj
    full += [0] * 7
    out = {}
    for key, seq in base.SEQ.items():
        out[key] = all(sum(full[i] * seq[m + len(full) - 1 - i] for i in range(len(full))) == 0
                       for m in range(0, 120))
    return out


def roots():
    mpmath.mp.dps = 80
    coeffs = [mpmath.mpf(v) for v in lengths._C]
    rts = mpmath.polyroots(coeffs, maxsteps=500, extraprec=400)
    mods = sorted((abs(z) for z in rts), reverse=True)
    lam = max(rts, key=lambda z: abs(z))
    return lam, mods


def irreducible_mod(p):
    r = len(lengths._C) - 1
    mod = [v % p for v in reversed(lengths._C)]

    def reduce(a):
        a = a[:]
        for k in range(len(a) - 1, r - 1, -1):
            v = a[k] % p
            if v:
                for i in range(r + 1):
                    a[k - r + i] = (a[k - r + i] - v * mod[i]) % p
        return [x % p for x in a[:r]]

    def mul(a, b):
        out = [0] * (2 * r - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    out[i + j] += x * y
        return reduce(out)

    def power(a, e):
        res = [1] + [0] * (r - 1)
        while e:
            if e & 1:
                res = mul(res, a)
            a = mul(a, a)
            e >>= 1
        return res

    x = [0, 1] + [0] * (r - 2)
    f = x
    for _ in range(r):
        f = power(f, p)
    if f != x:
        return False
    g = power(x, p)
    g[1] = (g[1] - 1) % p
    return _gcd_is_one(mod, g, p)


def _gcd_is_one(a, b, p):
    def trim(v):
        while v and v[-1] == 0:
            v.pop()
        return v

    a, b = trim(a[:]), trim(b[:])
    while b:
        inv = pow(b[-1], -1, p)
        while len(a) >= len(b):
            f = a[-1] * inv % p
            shift = len(a) - len(b)
            for i, v in enumerate(b):
                a[shift + i] = (a[shift + i] - f * v) % p
            a = trim(a)
            if not a:
                break
        a, b = b, a
    return len(a) == 1


if __name__ == '__main__':
    print('c irreducible modulo 5:', irreducible_mod(5))
    print('atoms', base.N, 'edges', base.EDGES, 'closure ok', base.verify())
    print('krylov (first 120 shifts, > 99):', krylov())
    lam, mods = roots()
    print('lambda', mpmath.nstr(lam.real, 40), abs(lam.imag) < 1e-60)
    print('second modulus', mpmath.nstr(mods[1], 12), 'roots with modulus > 1:', sum(1 for m in mods if m > 1 + mpmath.mpf(10) ** -30))
    print('c(1)', sum(lengths._C), 'c(0)', lengths._C[-1], 'max |c_i|', max(abs(v) for v in lengths._C))
    for key in base.SEQ:
        seq = base.SEQ[key][lengths._SHIFT:]
        top = len(lengths._C) - 1
        print(key, sum(v * seq[top - i] for i, v in enumerate(lengths._C)), lengths._SEQS[key][1:])
    present = set()
    cnt = [0] * base.N
    cnt[0] = 1
    for _ in range(200):
        nxt = [0] * base.N
        for x, v in enumerate(cnt):
            for c in base.CHILDREN[x]:
                nxt[c] += v
        cnt = nxt
    print('atoms present after 200 steps', sum(1 for v in cnt if v), 'absent', [base.ATOMS[i] for i, v in enumerate(cnt) if not v])
