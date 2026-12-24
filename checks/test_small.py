import time, sys
from primes import first_primes, primes_upto
from qmin import *

t0 = time.time()
# sieve sanity: pi(10^6)=78498, pi(10^7)=664579 ; compare small range with trial division
P7 = primes_upto(10 ** 7)
assert len(P7) == 664579 and (P7 <= 10 ** 6).sum() == 78498
def isprime(n):
    if n < 2: return False
    i = 2
    while i * i <= n:
        if n % i == 0: return False
        i += 1
    return True
assert [int(v) for v in P7[P7 < 20000]] == [n for n in range(20000) if isprime(n)]
print("sieve sanity ok")

P = first_primes(5000)
# A_N cross-check: numpy method vs binary splitting vs Horner
for N in [6, 7, 15, 16, 17, 100, 1000, 4999]:
    h = 0
    for n in range(N):
        h = 2 * h + int(P[n])
    assert A_of(P, N) == h == A_binsplit(P, N), N
print("A_N methods agree (small)")

nb = 0
for N in range(6, 61):
    A = A_of(P, N)
    pN1 = int(P[N])
    Ln, Ld, Un, Ud, C = interval(A, N, pN1)
    ab = brute(A, N, pN1)
    cand, how, cert, sc, _ = qmin_fast(A, N, pN1, margin=64)
    v, u = simplest_closed(Ln, Ld, Un, Ud)
    assert cert is not None, (N, how)
    assert (int(cand[0]), int(cand[1])) == ab == (int(v), int(u)), (N, ab, cand, (v, u))
    nb += 1
    if N % 10 == 0:
        print(N, ab, how, f"{time.time()-t0:.1f}s", flush=True)
print(f"brute force agrees for N=6..60 ({nb} cases)")

# larger N: compare fast method with plain CF simplest-fraction descent, several margins
P = first_primes(20001)
for N in list(range(61, 400)) + [500, 777, 1000, 2047, 2048, 2049, 3000, 5000, 8191, 12345, 20000]:
    A = A_of(P, N)
    pN1 = int(P[N])
    Ln, Ld, Un, Ud, C = interval(A, N, pN1)
    v, u = simplest_closed(Ln, Ld, Un, Ud)
    for mg in (8, 64, 200):
        cand, how, cert, sc, _ = qmin_fast(A, N, pN1, margin=mg)
        assert cert is not None and cand == (v, u), (N, mg, how)
print("fast method == plain descent for N in 61..399 and selected up to 20000; margins 8/64/200;", f"{time.time()-t0:.1f}s")
