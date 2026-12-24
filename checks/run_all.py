import sys, time, random
import numpy as np, gmpy2
import qmin
from primes import first_primes

Ns = [int(v) for v in sys.argv[1:]] or [66500, 10 ** 6, 10 ** 7, 3 * 10 ** 7]
T0 = time.time()
K = max(Ns) + 1
P = first_primes(K)
print(f"sieved first {K} primes in {time.time()-T0:.1f}s; p_K = {int(P[-1])}", flush=True)
# prime-table checks
if K >= 10 ** 6:
    print("p_(10^6) =", int(P[10 ** 6 - 1]), "(expected 15485863)", int(P[10 ** 6 - 1]) == 15485863)
if K >= 10 ** 7:
    print("p_(10^7) =", int(P[10 ** 7 - 1]), "(expected 179424673)", int(P[10 ** 7 - 1]) == 179424673)
assert np.all(np.diff(P) > 0)
random.seed(1)
idx = random.sample(range(K), 20000) + list(range(K - 2000, K))
assert all(gmpy2.is_prime(int(P[i])) for i in idx)
# no gaps: next_prime chain over sampled windows
for i in random.sample(range(K - 1), 2000):
    assert gmpy2.next_prime(int(P[i])) == int(P[i + 1])
print("prime table spot checks (is_prime on 22000 entries, next_prime adjacency on 2000) ok", flush=True)

for N in Ns:
    t = time.time()
    A1 = qmin.A_of(P, N)
    ta = time.time() - t
    if N <= 3 * 10 ** 7:
        t = time.time()
        A2 = qmin.A_binsplit(P, N)
        print(f"N={N}: A_N numpy-limb method ({ta:.1f}s) == binary splitting ({time.time()-t:.1f}s): {A1 == A2}", flush=True)
        assert A1 == A2
        del A2
    a, b, cert = qmin.report(N, P)
    mg = 64
    while cert is None and mg < 5000:
        mg *= 4
        print(f"  retrying with margin {mg}")
        cand, how, cert, sc, _ = qmin.qmin_fast(A1, N, int(P[N]), margin=mg, verbose=True)
        print("  ->", how, "certified" if cert else "NOT certified")
print(f"ALL DONE total {time.time()-T0:.1f}s", flush=True)
