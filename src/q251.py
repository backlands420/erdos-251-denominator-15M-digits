#!/usr/bin/env python3
"""Erdős #251: least reduced denominator of a rational in the rigorous enclosure
I_N = [(2A_N + p_{N+1}) / 2^{N+1}, (A_N + C_N) / 2^N],  A_N = sum_{n<=N} p_n 2^{N-n},
C_N = 2(N^2+4N+6)  (tail bound from Rosser–Schoenfeld p_k < k(log k + log log k) < 2k^2, k>=6).
If S = sum p_n/2^n were rational A/B in lowest terms, then B >= q_min(I_N).
q_min is found by the simultaneous continued-fraction (Stern–Brocot) descent of the two endpoints and
certified by its Farey parents.  Usage: q251.py N [N2 ...]
"""
import sys, time, hashlib
import numpy as np
import gmpy2
from gmpy2 import mpz

def primes_upto(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for p in range(2, int(n ** 0.5) + 1):
        if s[p]: s[p * p::p] = False
    return np.nonzero(s)[0]

def first_primes(k):
    import math
    n = max(30, int(k * (math.log(k) + math.log(math.log(k)))) + 10) if k > 5 else 30
    P = primes_upto(n)
    assert len(P) >= k
    return P[:k]

def weighted(P, l, r):
    """sum_{i=l}^{r-1} P[i] * 2^(r-1-i)"""
    if r - l <= 64:
        a = mpz(0)
        for i in range(l, r): a = (a << 1) + int(P[i])
        return a
    m = (l + r) // 2
    return (weighted(P, l, m) << (r - m)) + weighted(P, m, r)

def matprod(qs, l, r):
    """product of [[q,1],[1,0]] for q in qs[l:r]"""
    if r - l == 1:
        q = qs[l]; return (mpz(q), mpz(1), mpz(1), mpz(0))
    m = (l + r) // 2
    a, b, c, d = matprod(qs, l, m); e, f, g, h = matprod(qs, m, r)
    return (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)

def simplest(a, b, c, d):
    """least-denominator rational in [a/b, c/d] (0 < a/b < c/d). Returns (partial quotients list, final q)."""
    qs = []
    while True:
        q, r = gmpy2.f_divmod(a, b)
        if r == 0:
            qs.append(int(q)); return qs, 'lo-integer'
        if c >= (q + 1) * d:
            qs.append(int(q) + 1); return qs, 'int-inside'
        qs.append(int(q))
        a, b, c, d = d, c - q * d, b, r   # new lo = 1/(hi-q), new hi = 1/(lo-q)

def run(N, P):
    t0 = time.time()
    A = weighted(P, 0, N)
    pN1 = int(P[N])
    C = 2 * (N * N + 4 * N + 6)
    lo_n, lo_d = 2 * A + pN1, mpz(1) << (N + 1)
    hi_n, hi_d = A + C, mpz(1) << N
    g1 = gmpy2.gcd(lo_n, lo_d); g2 = gmpy2.gcd(hi_n, hi_d)
    lo_n //= g1; lo_d //= g1; hi_n //= g2; hi_d //= g2
    t1 = time.time()
    qs, how = simplest(lo_n, lo_d, hi_n, hi_d)
    t2 = time.time()
    # value a/b = [q0; q1, ..., qk]
    M = matprod(qs, 0, len(qs))
    num, den = M[0], M[2]
    # Farey parents: the two fractions [q0;...,q_{k-1}] and [q0;...,qk - 1]; derive via convergents
    if len(qs) >= 2:
        Mp = matprod(qs, 0, len(qs) - 1)
        p1, q1 = Mp[0], Mp[2]          # previous convergent h_{k-1}/k_{k-1}
        p0, q0 = Mp[1], Mp[3]          # h_{k-2}/k_{k-2}
    else:
        p1, q1, p0, q0 = mpz(1), mpz(0), mpz(0), mpz(1)
    # num/den = qk*h_{k-1} + h_{k-2}; parents: h_{k-1}/k_{k-1} and ((qk-1)h_{k-1}+h_{k-2})/((qk-1)k_{k-1}+k_{k-2})
    qk = qs[-1]
    pa, qa = p1, q1
    pb, qb = (qk - 1) * p1 + p0, (qk - 1) * q1 + q0
    if pa * qb > pb * qa:  # order so pa/qa < pb/qb
        pa, qa, pb, qb = pb, qb, pa, qa
    t3 = time.time()
    ok = (num == pa + pb and den == qa + qb and pb * qa - pa * qb == 1 and gmpy2.gcd(num, den) == 1
          and pa * lo_d < lo_n * qa            # pa/qa < lo
          and lo_n * den <= num * lo_d          # lo <= num/den
          and num * hi_d <= hi_n * den          # num/den <= hi
          and hi_n * qb < pb * hi_d)            # hi < pb/qb
    s = gmpy2.digits(den)
    h = hashlib.sha256(s.encode()).hexdigest()[:16]
    t4 = time.time()
    first, last = (s[:20], s[-20:]) if len(s) > 40 else (s, '')
    print(f"N={N} p_N+1={pN1} CFsteps={len(qs)} digits={len(s)} q_min={first}{'…'+last if last else ''} sha16={h} "
          f"certificate={'OK' if ok else 'FAIL'} ({how}) times: setup {t1-t0:.1f}s cf {t2-t1:.1f}s build {t3-t2:.1f}s check+str {t4-t3:.1f}s", flush=True)
    return ok


# ---------------- fast continued fractions (Lehmer-style chunks, verified by back-substitution) -------------
def cf_plain(a, b, stopbits=-1):
    qs = []
    while b != 0 and b.bit_length() > stopbits:
        q, r = gmpy2.f_divmod(a, b); qs.append(int(q)); a, b = b, r
    return qs, a, b

def apply_inv(qs, a, b):
    """given (a,b) = M(a',b'), M=prod [[q,1],[1,0]], return (a',b')"""
    if not qs: return a, b
    h1, h0, k1, k0 = matprod(qs, 0, len(qs))   # [[h_k, h_{k-1}],[k_k, k_{k-1}]]
    det = 1 if len(qs) % 2 == 0 else -1
    a2 = det * (k0 * a - h0 * b); b2 = det * (-k1 * a + h1 * b)
    return a2, b2

def cf_fast(a, b, K=1 << 16):
    a, b = mpz(a), mpz(b)
    out = []
    while b != 0:
        n = a.bit_length()
        if n <= 2 * K:
            qs, a, b = cf_plain(a, b); out += qs; break
        s = n - K
        a1, b1 = a >> s, b >> s
        qs, _, _ = cf_plain(a1, b1, stopbits=K // 2 + 64)
        while True:
            a2, b2 = apply_inv(qs, a, b)
            if a2 > b2 >= 0 and (b2 > 0 or True): break
            qs = qs[:-1]
            if not qs: break
        if not qs:   # fall back one exact step
            q, r = gmpy2.f_divmod(a, b); out.append(int(q)); a, b = b, r; continue
        out += qs; a, b = a2, b2
    return out

def from_cf(qs):
    M = matprod(qs, 0, len(qs)); return M[0], M[2]

def run_fast(N, P):
    t0 = time.time()
    A = weighted(P, 0, N); pN1 = int(P[N]); C = 2 * (N * N + 4 * N + 6)
    lo_n, lo_d = 2 * A + pN1, mpz(1) << (N + 1); hi_n, hi_d = A + C, mpz(1) << N
    g1 = gmpy2.gcd(lo_n, lo_d); g2 = gmpy2.gcd(hi_n, hi_d)
    lo_n //= g1; lo_d //= g1; hi_n //= g2; hi_d //= g2
    t1 = time.time()
    X = cf_fast(lo_n, lo_d); Y = cf_fast(hi_n, hi_d)
    assert from_cf(X) == (lo_n, lo_d) and from_cf(Y) == (hi_n, hi_d)
    i = 0
    while i < min(len(X), len(Y)) and X[i] == Y[i]: i += 1
    pre = X[:i]
    cands = []
    for t in set(v for v in (X[i] if i < len(X) else None, Y[i] if i < len(Y) else None) if v is not None):
        for u in (t, t + 1): cands.append(pre + [u])
    best = None
    for c in cands:
        num, den = from_cf(c)
        if lo_n * den <= num * lo_d and num * hi_d <= hi_n * den and (best is None or den < best[1]):
            best = (num, den, c)
    t2 = time.time()
    num, den, qs = best
    Mp = matprod(qs, 0, len(qs) - 1); p1, q1, p0, q0 = Mp[0], Mp[2], Mp[1], Mp[3]
    qk = qs[-1]; pa, qa = p1, q1; pb, qb = (qk - 1) * p1 + p0, (qk - 1) * q1 + q0
    if pa * qb > pb * qa: pa, qa, pb, qb = pb, qb, pa, qa
    ok = (num == pa + pb and den == qa + qb and pb * qa - pa * qb == 1 and gmpy2.gcd(num, den) == 1
          and pa * lo_d < lo_n * qa and lo_n * den <= num * lo_d and num * hi_d <= hi_n * den and hi_n * qb < pb * hi_d)
    s = gmpy2.digits(den); h = hashlib.sha256(s.encode()).hexdigest()[:16]
    t3 = time.time()
    print(f"FAST N={N} p_N+1={pN1} CFsteps={len(qs)} digits={len(s)} q_min={s[:20]}…{s[-20:]} sha16={h} "
          f"certificate={'OK' if ok else 'FAIL'} times: setup {t1-t0:.1f}s cf {t2-t1:.1f}s check+str {t3-t2:.1f}s", flush=True)
    return ok, den


if __name__ == '__main__':
    # usage: python3 q251.py [--slow] N [N ...]   (--slow: plain simultaneous descent, quadratic time)
    args = sys.argv[1:]; slow = '--slow' in args
    Ns = [int(x) for x in args if x != '--slow']
    P = first_primes(max(Ns) + 1)
    assert int(P[0]) == 2 and int(P[5]) == 13
    for N in Ns: (run if slow else run_fast)(N, P)
