import decimal
from decimal import Decimal

import audioactive as base
import digits

d0 = digits._D0
rows = base.lens(d0 + 900)
with decimal.localcontext() as ctx:
    ctx.prec = 600
    lam = Decimal(digits._LAMF) / Decimal(2) ** (2 * digits._Q)
    worst = Decimal(0)
    for c in range(base.N):
        alpha = Decimal(digits._AM[c]) / Decimal(2) ** (2 * digits._Q)
        for d in range(d0, d0 + 901, 30):
            approx = alpha * lam ** d
            err = abs(approx - rows[d][c]) / lam ** d
            worst = max(worst, err)
    print('worst error relative to lambda^d: 2^', float(worst.ln() / Decimal(2).ln()))
