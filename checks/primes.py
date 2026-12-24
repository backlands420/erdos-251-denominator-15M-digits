"""Own segmented odd-only sieve of Eratosthenes (numpy)."""
import numpy as np, math


def small_sieve(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(math.isqrt(n)) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]


def primes_upto(limit, seg=1 << 24):
    """All primes <= limit as int64 numpy array."""
    base = small_sieve(int(math.isqrt(limit)) + 1)
    out = [np.array([2], dtype=np.int64)]
    oddbase = base[base > 2]
    # segment covers odd numbers lo, lo+2, ..., lo+2*(seg-1)
    lo = 3
    while lo <= limit:
        hi = min(lo + 2 * seg, limit + 2)  # exclusive-ish bound on numbers
        cnt = (hi - lo) // 2
        mark = np.ones(cnt, dtype=bool)
        for p in oddbase:
            p = int(p)
            if p * p >= lo + 2 * cnt:
                break
            start = max(p * p, ((lo + p - 1) // p) * p)
            if start % 2 == 0:
                start += p
            mark[(start - lo) // 2::p] = False
        nums = lo + 2 * np.nonzero(mark)[0].astype(np.int64)
        nums = nums[nums <= limit]
        out.append(nums)
        lo += 2 * cnt
    return np.concatenate(out)


def first_primes(k):
    """p_1..p_k (numpy int64). Uses p_k < k(log k + log log k) for k >= 6."""
    if k < 6:
        lim = 15
    else:
        lim = int(k * (math.log(k) + math.log(math.log(k)))) + 1
    P = primes_upto(lim)
    assert len(P) >= k
    return P[:k]


if __name__ == "__main__":
    import time
    t = time.time()
    P = first_primes(10 ** 6)
    print(P[:10], P[999999], time.time() - t)
