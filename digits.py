import decimal
import math
from decimal import Decimal

import audioactive as base
import lengths as length_mod

_B = 512
_D0 = 2600
_Q = 640
_P = int(0.383 * _B) + 160
_S = length_mod._SHIFT
_CTX = length_mod._CTX
_QP = length_mod._Q
_C = length_mod._C
_N = base.N
_CH = base.CHILDREN


class _Ambiguous(Exception):
    pass


def _setup():
    lens = base.lens(_D0)
    top = len(_C) - 1
    csum = sum(_C)
    consts = []
    uf = []
    for c in range(_N):
        s = [lens[i + _S][c] for i in range(top + 1)]
        const = sum(v * s[top - i] for i, v in enumerate(_C))
        g = math.gcd(const, csum)
        num, den = const // g, csum // g
        if den < 0:
            num, den = -num, -den
        u = [den * lens[i + _S][c] - num for i in range(top + 120)]
        for d in range(top, len(u)):
            assert u[d] == sum(_QP[m - 1] * u[d - m] for m in range(1, top + 1))
        f = abs(csum) // den
        uf.append([f * v for v in u[:top]])
        consts.append(f * num)
    with decimal.localcontext() as ctx:
        ctx.prec = 520
        lam = Decimal('1.3035772690342963912570991121525518907307025046594')
        for _ in range(14):
            f = Decimal(0)
            g = Decimal(0)
            for v in _C:
                g = g * lam + f
                f = f * lam + v
            lam -= f / g
        one = Decimal(1)
        scale = Decimal(2) ** (2 * _Q)
        lam_fixed = int((lam * scale).to_integral_value())
        inv_fixed = int((one / lam * scale).to_integral_value())
        pw = lam ** _D0
        am = [int((Decimal(lens[_D0][c]) / pw * scale).to_integral_value()) for c in range(_N)]
    return uf, consts, lam_fixed, inv_fixed, am


_UF, _CONST, _LAMF, _INVF, _AM = _setup()
_A = 2 * _Q


def _norm(m, e):
    sh = m.bit_length() - _Q
    if sh > 0:
        return m >> sh, e + sh
    return m, e


_LAM = _norm(_LAMF, -_A)
_INV = _norm(_INVF, -_A)


def _mulp(a, b):
    return _norm(a[0] * b[0], a[1] + b[1])


def _lpow(d):
    r = (1, 0)
    b = _LAM
    while d:
        if d & 1:
            r = _mulp(r, b)
        d >>= 1
        if d:
            b = _mulp(b, b)
    return r


def _pack(v, w):
    z = '0' * w
    pos = Decimal(''.join([str(x).rjust(w, '0') if x > 0 else z for x in reversed(v)]))
    neg = Decimal(''.join([str(-x).rjust(w, '0') if x < 0 else z for x in reversed(v)]))
    return pos - neg


def _mul(a, b):
    r = len(a)
    w = max(x.adjusted() for x in a) + max(x.adjusted() for x in b) + 6
    v = _pack(a, w) * _pack(b, w)
    count = 2 * r - 1
    hs = '5' + '0' * (w - 1)
    s = str(v + Decimal(hs * count)).rjust(count * w, '0')
    half = Decimal(hs)
    end = len(s)
    return [Decimal(s[end - (i + 1) * w:end - i * w]) - half for i in range(count)]


def _xpow(d):
    q = _QP
    r = len(q)
    a = [Decimal(0)] * r
    a[1] = Decimal(1)
    for c in bin(d)[3:]:
        a = length_mod._reduce(_mul(a, a), q, r)
        if c == '1':
            a = [Decimal(0)] + a
            v = a.pop()
            for j in range(r):
                a[r - 1 - j] += q[j] * v
    return a


_CP = []
_XB = []


def _checkpoint(j):
    with decimal.localcontext(_CTX):
        if not _CP:
            _CP.append(_xpow(_D0 - _S))
            _XB.append(_xpow(_B))
        while len(_CP) <= j:
            _CP.append(length_mod._reduce(_mul(_CP[-1], _XB[0]), _QP, len(_QP)))
    return _CP[j]


def _exact(a, z):
    top = len(_QP)
    g = [0] * top
    h = 0
    for c, v in enumerate(z):
        if v:
            row = _UF[c]
            for i in range(top):
                g[i] += v * row[i]
            h += v * _CONST[c]
    with decimal.localcontext(_CTX):
        t = sum([a[i] * g[i] for i in range(top)])
        return (int(t) + h) // abs(sum(_C))


def _run(x, key, cur, bot, a):
    s = max(0, key.bit_length() - _P)
    kt = key >> s
    tol = 6 * (cur - bot) + 8
    m, e = _lpow(cur - 1)
    z = [0] * _N
    for _ in range(cur - bot):
        ch = _CH[x]
        ex = e - _A - s
        cums = [0]
        for c in ch:
            v = _AM[c] * m
            v = v >> -ex if ex < 0 else v << ex
            cums.append(cums[-1] + v)
        j = 0
        for i in range(1, len(ch)):
            gap = kt - cums[i]
            if -tol <= gap <= tol:
                raise _Ambiguous
            if gap > 0:
                j = i
        kt -= cums[j]
        nz = [0] * _N
        for xx, v in enumerate(z):
            if v:
                for c in _CH[xx]:
                    nz[c] += v
        for c in ch[:j]:
            nz[c] += 1
        z = nz
        x = ch[j]
        m, e = _mulp((m, e), _INV)
    key -= _exact(a, z)
    unit = [0] * _N
    unit[x] = 1
    if not 0 <= key < _exact(a, unit):
        raise _Ambiguous
    return x, key


def _fast(n, k):
    t = n - 1
    x = 0
    key = k
    cur = t
    j = (t - 1 - _D0) // _B
    while j >= 0:
        bot = _D0 + j * _B
        x, key = _run(x, key, cur, bot, _checkpoint(j))
        cur = bot
        j -= 1
    lens = base.lens(_D0)
    while cur:
        row = lens[cur - 1]
        for c in _CH[x]:
            if key < row[c]:
                x = c
                break
            key -= row[c]
        else:
            raise _Ambiguous
        cur -= 1
    if not 0 <= key < len(base.ATOMS[x]):
        raise _Ambiguous
    return base.ATOMS[x][key]


def digit_table(n, k):
    t = n - 1
    table = base.lens(t)
    if not 0 <= k < table[t][0]:
        raise IndexError(k)
    x = 0
    while t:
        row = table[t - 1]
        for c in _CH[x]:
            if k < row[c]:
                x = c
                break
            k -= row[c]
        t -= 1
    return base.ATOMS[x][k]


def digit(n, k):
    if n - 1 <= _D0 + 1:
        return digit_table(n, k)
    if not 0 <= k < length_mod.length(n):
        raise IndexError(k)
    try:
        return _fast(n, k)
    except _Ambiguous:
        return digit_table(n, k)
