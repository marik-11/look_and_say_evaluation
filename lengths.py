import decimal
import math
from decimal import Decimal

import audioactive as base

_CTX = decimal.Context(prec=decimal.MAX_PREC, Emax=decimal.MAX_EMAX, Emin=decimal.MIN_EMIN,
                       traps=[decimal.InvalidOperation, decimal.DivisionByZero])
_SWITCH = 1 << 12
_BIL = 12


_Q = list(base.REC['length'])
_SHIFT = 0
while _Q[-1] == 0:
    _Q.pop()
    _SHIFT += 1


def _deflate():
    poly = [1] + [-c for c in _Q]
    out = [poly[0]]
    for c in poly[1:-1]:
        out.append(c + out[-1])
    assert poly[-1] + out[-1] == 0
    return out


_C = _deflate()
_Q = [-c for c in _C[1:]]
_SEQS = {}
for _key, _seq in base.SEQ.items():
    _seq = _seq[_SHIFT:]
    _top = len(_C) - 1
    _const = sum(c * _seq[_top - i] for i, c in enumerate(_C))
    _g = math.gcd(_const, sum(_C))
    _num, _den = _const // _g, sum(_C) // _g
    if _den < 0:
        _num, _den = -_num, -_den
    _SEQS[_key] = ([_den * v - _num for v in _seq], _num, _den)
del _key, _seq, _top, _const, _g, _num, _den


def _reduce(p, q, r):
    top = max(abs(c) for c in q)
    for k in range(len(p) - 1, r - 1, -1):
        v = p[k]
        if v:
            m = [0, v]
            for c in range(2, top + 1):
                m.append(m[-1] + v)
            for i, c in enumerate(q):
                if c > 0:
                    p[k - 1 - i] += m[c]
                elif c < 0:
                    p[k - 1 - i] -= m[-c]
    del p[r:]
    return p


def _square_int(a, q):
    r = len(q)
    bits = 2 * max(x.bit_length() for x in a) + r.bit_length() + 2
    nb = bits // 8 + 1
    pos = b''.join([max(x, 0).to_bytes(nb, 'little') for x in a])
    neg = b''.join([max(-x, 0).to_bytes(nb, 'little') for x in a])
    v = int.from_bytes(pos, 'little') - int.from_bytes(neg, 'little')
    v *= v
    count = 2 * r - 1
    shift = int.from_bytes((b'\x00' * (nb - 1) + b'\x80') * count, 'little')
    raw = (v + shift).to_bytes(nb * count, 'little')
    half = 1 << (8 * nb - 1)
    return [int.from_bytes(raw[i * nb:(i + 1) * nb], 'little') - half for i in range(count)]


def _square_dec(a, q):
    r = len(q)
    width = 2 * max(x.adjusted() for x in a) + 5
    zero = '0' * width
    pos = Decimal(''.join([str(x).rjust(width, '0') if x > 0 else zero for x in reversed(a)]))
    neg = Decimal(''.join([str(-x).rjust(width, '0') if x < 0 else zero for x in reversed(a)]))
    v = pos - neg
    v *= v
    count = 2 * r - 1
    half_str = '5' + '0' * (width - 1)
    s = str(v + Decimal(half_str * count)).rjust(count * width, '0')
    half = Decimal(half_str)
    end = len(s)
    return [Decimal(s[end - (i + 1) * width:end - i * width]) - half for i in range(count)]


def _dot(a, seq, off):
    return sum([x * seq[k + off] for k, x in enumerate(a)])


def _finish(v, key):
    return (int(v) + _SEQS[key][1]) // _SEQS[key][2]


def _linear(keys, n):
    q = _Q
    if n < len(base.SEQ['length']):
        return tuple(base.SEQ[key][n] for key in keys)
    d = n - _SHIFT
    r = len(q)
    a = [0] * r
    a[1] = 1
    bits = bin(d)[3:]
    dec = False
    with decimal.localcontext(_CTX):
        if len(keys) == 1 and len(bits) >= _BIL:
            return (_bilinear(keys[0], bits, q, r),)
        for i, c in enumerate(bits):
            if not dec and max(x.bit_length() for x in a) > _SWITCH:
                a = [Decimal(x) for x in a]
                dec = True
            p = (_square_dec if dec else _square_int)(a, q)
            b = int(c)
            if i == len(bits) - 1:
                return tuple(_finish(_dot(p, _SEQS[key][0], b), key) for key in keys)
            a = _reduce(p, q, r)
            if b:
                a = [a[-1] * 0] + a
                v = a.pop()
                for j in range(r):
                    a[r - 1 - j] += q[j] * v


def _bilinear(key, bits, q, r):
    a = [0] * r
    a[1] = 1
    dec = False
    for c in bits[:-1]:
        if not dec and max(x.bit_length() for x in a) > _SWITCH:
            a = [Decimal(x) for x in a]
            dec = True
        a = _reduce((_square_dec if dec else _square_int)(a, q), q, r)
        if c == '1':
            a = [a[-1] * 0] + a
            v = a.pop()
            for j in range(r):
                a[r - 1 - j] += q[j] * v
    if not dec:
        a = [Decimal(x) for x in a]
    b = int(bits[-1])
    seq = _SEQS[key][0]
    y = [sum([a[j] * seq[i + j + b] for j in range(r)]) for i in range(r)]
    return _finish(sum([a[i] * y[i] for i in range(r)]), key)


def length(n):
    return _linear(('length',), n - 1)[0]


def counts(n):
    return _linear((1, 2, 3), n - 1)
