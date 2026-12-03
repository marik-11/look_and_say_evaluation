import math

import mpmath

import audioactive as base
import digits
import lengths

mpmath.mp.dps = 260
r = len(lengths._C) - 1
roots = mpmath.polyroots([mpmath.mpf(v) for v in lengths._C], maxsteps=2000, extraprec=1500)
lam = max(roots, key=abs)
rest = [z for z in roots if z is not lam]
mu = max(abs(z) for z in rest)
top = len(lengths._C) - 1
csum = sum(lengths._C)
rows = base.lens(top + 80)
worst = mpmath.mpf(0)
check = mpmath.mpf(0)
for x in range(base.N):
    seq = [rows[i + 7][x] for i in range(top + 40)]
    kappa = sum(v * seq[top - i] for i, v in enumerate(lengths._C))
    g = math.gcd(kappa, csum)
    rho = abs(csum) // g
    lam_seq = [rho * v + rho * kappa // 6 for v in seq]
    qt = [mpmath.mpf(lengths._C[i]) for i in range(top + 1)]
    num = [sum(qt[j] * lam_seq[i - j] for j in range(i + 1)) for i in range(top)]
    betas = []
    for z in roots:
        rho_t = 1 / z
        pz = sum(num[i] * rho_t ** i for i in range(top))
        dq = sum(qt[i] * i * rho_t ** (i - 1) for i in range(1, top + 1))
        betas.append(-pz / (rho_t * dq))
    pred = sum(b * z ** (top + 5) for b, z in zip(betas, roots))
    check = max(check, abs(pred - lam_seq[top + 5]) / (1 + abs(lam_seq[top + 5])))
    other = sum(abs(b) for b, z in zip(betas, roots) if z is not lam)
    cx = other / (rho * mu ** 7) + abs(mpmath.mpf(kappa)) / 6
    worst = max(worst, cx)
d0 = digits._D0
bound = 2 * worst * (mu / lam) ** d0
print('mu', mpmath.nstr(mu, 12), 'lambda', mpmath.nstr(abs(lam), 12))
print('max reconstruction error of spectral formula', mpmath.nstr(check, 3))
print('C', mpmath.nstr(worst, 8), 'log2 C', mpmath.nstr(mpmath.log(worst, 2), 6))
print('log2 of bound 2*C*(mu/lambda)^D0', mpmath.nstr(mpmath.log(bound, 2), 8))
