import sys
import time

import baselines
import lengths

METHODS = {
    'direct': lambda n: baselines.counts_direct(n)[0],
    'vector': lambda n: baselines.counts_vector(n)[0],
    'matrix': baselines.length_matrix,
    'fiduccia': baselines.length_fiduccia,
    'new': lengths.length,
    'new_counts': lambda n: sum(lengths.counts(n)),
}

method, n, repeat = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 1
best = None
for _ in range(repeat):
    t = time.perf_counter()
    v = METHODS[method](n)
    dt = time.perf_counter() - t
    best = dt if best is None else min(best, dt)
print(method, n, round(best, 4), v.bit_length(), v % ((1 << 61) - 1), flush=True)
