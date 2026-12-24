import random, time
import qmin
from qmin import *

random.seed(12345)
t0 = time.time()
# 1) recursive reduce vs naive Euclid on random inputs, with small NAIVE threshold
for NB in (130, 300, 2048):
    qmin.NAIVE_BITS = NB
    for trial in range(300):
        n = random.randint(50, 6000)
        A = mpz(random.getrandbits(n)) | (mpz(1) << n)
        B = mpz(random.getrandbits(n))
        if random.random() < 0.3:
            B = mpz(random.getrandbits(random.randint(1, n)))
        if B == 0 or B >= A:
            continue
        k = random.randint(0, n)
        M1, a1, b1, s1, _ = reduce(A, B, k)
        M2, a2, b2, s2, _ = naive_reduce(A, B, k)
        assert (M1, a1, b1, s1) == (M2, a2, b2, s2), (NB, n, k)
print("reduce == naive Euclid on random inputs", f"{time.time()-t0:.1f}s")

# 2) qmin_fast on random x with random lower offsets (exercises divergence branch)
cnt = {"div": 0, "ok": 0}
for NB in (130, 2048):
    qmin.NAIVE_BITS = NB
    for trial in range(3000):
        N = random.randint(6, 3000)
        A = mpz(random.getrandbits(N + 2)) | (mpz(1) << (N + 1))
        C = 2 * (N * N + 4 * N + 6)
        pN1 = random.choice([random.randint(1, 2 * C - 1), random.randint(1, 50), 2 * C - random.randint(1, 5)])
        Ln, Ld, Un, Ud, _ = interval(A, N, pN1)
        v, u = simplest_closed(Ln, Ld, Un, Ud)
        for mg in (4, 64):
            try:
                cand, how, cert, sc, _ = qmin_fast(A, N, pN1, margin=mg)
            except AssertionError:
                continue  # overshoot: allowed to fail loudly, never silently
            if cert is not None:
                assert cand == (v, u), (N, pN1, mg, how)
                cnt["div" if "divergence" in how else "ok"] += 1
            else:
                # uncertified candidate must not be claimed; record
                cnt.setdefault("uncert", 0)
                cnt["uncert"] += 1
print("random-interval stress:", cnt, f"{time.time()-t0:.1f}s")
