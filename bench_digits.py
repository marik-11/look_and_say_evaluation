import random
import resource
import sys
import time

import digits
import lengths

method, n = sys.argv[1], int(sys.argv[2])
queries = int(sys.argv[3]) if len(sys.argv) > 3 else 5
total = lengths.length(n)
rng = random.Random(n)
ks = [rng.randrange(total) for _ in range(queries + 1)]
f = digits.digit if method == 'new' else digits.digit_table
t = time.perf_counter()
first = f(n, ks[0])
t_first = time.perf_counter() - t
t = time.perf_counter()
rest = [f(n, k) for k in ks[1:]]
t_next = (time.perf_counter() - t) / queries
rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024
print(method, n, round(t_first, 3), round(t_next, 4), rss, first + ''.join(rest), flush=True)
