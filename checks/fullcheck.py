import time, gmpy2
from primes import first_primes
t=time.time()
P = first_primes(30000001)
L = P.tolist()
print("pi(1e8) =", sum(1 for v in L if v <= 10**8), "(standard 5761455)")
print("pi(5e8) =", sum(1 for v in L if v <= 5*10**8), "(standard 26355867)")
assert L[0] == 2
np_ = gmpy2.next_prime
bad = 0
for i in range(len(L)-1):
    if np_(L[i]) != L[i+1]:
        bad += 1
print("full next_prime adjacency check over p_1..p_30000001: mismatches =", bad, f"{time.time()-t:.1f}s")
print("max p_k/(2k^2) for k>=6:", max(L[k-1]/(2*k*k) for k in range(6, len(L)+1, 1000)))
