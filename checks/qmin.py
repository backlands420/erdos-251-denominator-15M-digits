"""Independent check: least denominator of a fraction in I_N for Erdos #251.

Method: continued fraction of x = A_N / 2^N via an own recursive (Lehmer/half-gcd
style, with exact fix-up) Euclidean reduction, then scanning convergents and
intermediate fractions of x above x (Legendre-type search), then a Farey-parent
certificate computed from the candidate alone (modular inverse)."""
import sys, time, math, hashlib
from collections import deque
import numpy as np
import gmpy2
from gmpy2 import mpz
from primes import first_primes

NAIVE_BITS = 2048


# ---------------------------------------------------------------- A_N
def A_of(P, N):
    """A_N = sum_{n=1}^N p_n 2^{N-n}, P = numpy array with P[n-1] = p_n."""
    R = P[:N][::-1].astype(np.uint64)  # R[pos] = p_{N-pos}
    pad = (-N) % 16
    R = np.concatenate([R, np.zeros(pad, dtype=np.uint64)]).reshape(-1, 16)
    sh = np.arange(16, dtype=np.uint64)
    V = (R << sh).sum(axis=1, dtype=np.uint64)  # each < 16*2^45 < 2^50
    A = mpz(0)
    for t in range(4):
        v = ((V >> np.uint64(16 * t)) & np.uint64(0xFFFF)).astype('<u2')
        A += mpz(int.from_bytes(v.tobytes(), 'little')) << (16 * t)
    return A


def A_binsplit(P, N):
    """independent: binary splitting V(l,r) = sum_{n=l}^{r-1} p_n 2^{r-1-n}."""
    L = [int(v) for v in P[:N]]

    def rec(l, r):
        if r - l <= 32:
            v = 0
            for n in range(l, r):
                v = 2 * v + L[n]
            return mpz(v)
        m = (l + r) // 2
        return (rec(l, m) << (r - m)) + rec(m, r)
    return rec(0, N)


# ---------------------------------------------------------------- Euclid reduction
def mmul(X, Y):
    a, b, c, d = X
    e, f, g, h = Y
    return (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)


def naive_reduce(a, b, k):
    lim = mpz(1) << k
    m00, m01, m10, m11 = mpz(1), mpz(0), mpz(0), mpz(1)
    tail = deque(maxlen=64)
    steps = 0
    while b >= lim and b > 0:
        q, r = gmpy2.f_divmod(a, b)
        a, b = b, r
        m00, m01 = q * m00 + m01, m00
        m10, m11 = q * m10 + m11, m10
        tail.append(q)
        steps += 1
    return (m00, m01, m10, m11), a, b, steps, tail


def reduce(A, B, k):
    """True Euclidean steps on (A,B) (A > B > 0) until B < 2^k.
    Returns M=(m00,m01,m10,m11) with (A,B)^T = M (a,b)^T, a, b, #steps, tail of quotients."""
    A, B = mpz(A), mpz(B)
    M = (mpz(1), mpz(0), mpz(0), mpz(1))
    steps = 0
    tail = deque(maxlen=64)
    lim = mpz(1) << k
    while B >= lim and B > 0:
        n = A.bit_length()
        if n <= NAIVE_BITS:
            M2, A, B, s2, t2 = naive_reduce(A, B, k)
            M = mmul(M, M2); steps += s2; tail.extend(t2)
            break
        d = n - k
        step = min(d, n // 4)
        h = n - 2 * step - 64
        Mt, _, _, st, tl = reduce(A >> h, B >> h, step + 64)
        tl = deque(tl, maxlen=64)
        ok = False
        while st > 0:
            m00, m01, m10, m11 = Mt
            det = 1 if st % 2 == 0 else -1
            a2 = det * (m11 * A - m01 * B)
            b2 = det * (m00 * B - m10 * A)
            if a2 > b2 > 0:
                ok = True
                break
            # back off one quotient
            if not tl:
                raise RuntimeError("backoff exhausted")
            q = tl.pop()
            Mt = (m01, m00 - q * m01, m11, m10 - q * m11)
            st -= 1
        if ok:
            M = mmul(M, Mt); steps += st; tail.extend(tl)
            A, B = a2, b2
        else:
            # guarantee progress: one plain Euclid step
            q, r = gmpy2.f_divmod(A, B)
            A, B = B, r
            M = mmul(M, (q, mpz(1), mpz(1), mpz(0))); steps += 1; tail.append(q)
    return M, A, B, steps, tail


# ---------------------------------------------------------------- interval & certificate
def interval(A, N, pN1):
    C = 2 * (N * N + 4 * N + 6)
    Ln, Ld = 2 * A + pN1, mpz(1) << (N + 1)
    Un, Ud = A + C, mpz(1) << N
    return Ln, Ld, Un, Ud, C


def certify(a, b, Ln, Ld, Un, Ud):
    """Farey-parent certificate: returns (a1,b1,a2,b2) if q_min = b is proven, else None."""
    a, b = mpz(a), mpz(b)
    if gmpy2.gcd(a, b) != 1:
        return None
    if b == 1:
        a1, b1, a2, b2 = a - 1, mpz(1), mpz(1), mpz(0)
    else:
        b1 = gmpy2.invert(a, b)          # a*b1 = 1 mod b, 0 < b1 < b
        a1 = (a * b1 - 1) // b
        assert a * b1 - a1 * b == 1
        a2, b2 = a - a1, b - b1
    if a2 * b1 - a1 * b2 != 1 or b1 <= 0 or b2 < 0 or a1 + a2 != a or b1 + b2 != b:
        return None
    in_I = (Ln * b <= a * Ld) and (a * Ud <= Un * b)
    left_out = a1 * Ld < Ln * b1                  # a1/b1 < L
    right_out = (b2 == 0) or (Un * b2 < a2 * Ud)  # U < a2/b2
    if in_I and left_out and right_out:
        return a1, b1, a2, b2
    return None


def simplest_closed(an, ad, bn, bd):
    """simplest fraction v/u in [an/ad, bn/bd] (0 < an/ad <= bn/bd), plain CF descent."""
    # returns (v, u)
    # recursive form with matrices to avoid recursion depth
    P0, P1, Q0, Q1 = 0, 1, 1, 0  # convergent bookkeeping: value = (P1*t+P0)/(Q1*t+Q0)
    while True:
        c = -((-an) // ad)  # ceil(alpha)
        if c * bd <= bn:  # integer c in [alpha, beta]
            return P1 * c + P0, Q1 * c + Q0
        fl = an // ad
        # alpha, beta in (fl, fl+1): t in [1/(beta-fl), 1/(alpha-fl)]
        an, ad, bn, bd = bd, bn - fl * bd, ad, an - fl * ad
        P0, P1 = P1, P1 * fl + P0
        Q0, Q1 = Q1, Q1 * fl + Q0


# ---------------------------------------------------------------- main search
def qmin_fast(A, N, pN1, margin=64, verbose=False):
    Ln, Ld, Un, Ud, C = interval(A, N, pN1)
    B = mpz(1) << N
    t0 = time.time()
    kt = N // 2 + (C.bit_length() + 1) // 2 + margin
    M, a, b, steps, _ = reduce(A, B, kt)
    t1 = time.time()
    if verbose:
        print(f"  [reduce] {steps} partial quotients in {t1-t0:.1f}s; remainder bits {a.bit_length()},{b.bit_length()}", flush=True)
    # sanity: exact identity
    m00, m01, m10, m11 = M
    assert m00 * a + m01 * b == A and m10 * a + m11 * b == B
    assert a > b > 0
    pi, pim1, qi, qim1 = m00, m01, m10, m11   # p_i, p_{i-1}, q_i, q_{i-1}; (a,b) = (r_{i-1}, r_i)
    i = steps - 1
    scanned = 0
    while True:
        rp, rc = a, b
        aq = rp // rc                               # a_{i+1}
        if i % 2 == 0:
            # m_j = (j p_i + p_{i-1})/(j q_i + q_{i-1}) > x, m_j - x = (rp - j rc)/(B Q_j)
            num = rp - C * qim1
            den = rc + C * qi
            jlo = max(1, -((-num) // den))
            jhi = (2 * rp - pN1 * qim1) // (pN1 * qi + 2 * rc)
            if jlo <= aq:
                if jlo <= jhi:
                    cand = (jlo * pi + pim1, jlo * qi + qim1)
                    how = f"semiconvergent j={jlo} of a_{i+1}={aq}" if jlo < aq else f"convergent p_{i+1}/q_{i+1}"
                    t2 = time.time()
                    cert = certify(cand[0], cand[1], Ln, Ld, Un, Ud)
                    return cand, how, cert, scanned, (t1 - t0, time.time() - t1)
                else:
                    # divergence: f = m_jlo in (x, L), g = m_{jlo-1} > U
                    fn, fd = jlo * pi + pim1, jlo * qi + qim1
                    gn, gd = (jlo - 1) * pi + pim1, (jlo - 1) * qi + qim1
                    assert gn * fd - fn * gd == 1
                    zLn, zLd = Ln * fd - fn * Ld, gn * Ld - Ln * gd
                    zUn, zUd = Un * fd - fn * Ud, gn * Ud - Un * gd
                    assert zLn > 0 and zLd > 0 and zUn > 0 and zUd > 0
                    v, u = simplest_closed(zLn, zLd, zUn, zUd)
                    cand = (u * fn + v * gn, u * fd + v * gd)
                    cert = certify(cand[0], cand[1], Ln, Ld, Un, Ud)
                    return cand, f"divergence branch (level {i}, j={jlo}) + simplest v/u={v}/{u}", cert, scanned, (t1 - t0, time.time() - t1)
        # Euclid step
        a, b = rc, rp - aq * rc
        pi, pim1 = aq * pi + pim1, pi
        qi, qim1 = aq * qi + qim1, qi
        i += 1
        scanned += 1
        if b == 0:
            raise RuntimeError("x fully expanded without candidate")


def brute(A, N, pN1):
    Ln, Ld, Un, Ud, C = interval(A, N, pN1)
    Ln, Ld, Un, Ud = int(Ln), int(Ld), int(Un), int(Ud)
    b = 1
    while True:
        a = -((-Ln * b) // Ld)
        if a * Ud <= Un * b:
            return a, b
        b += 1


def report(N, P, verbose=True):
    t0 = time.time()
    A = A_of(P, N)
    pN1 = int(P[N])
    tA = time.time() - t0
    cand, how, cert, scanned, (tr, ts) = qmin_fast(A, N, pN1, verbose=verbose)
    t1 = time.time()
    a, b = cand
    s = b.digits(10)
    tdig = time.time() - t1
    h = hashlib.sha256(s.encode('ascii')).hexdigest()[:16]
    print(f"N = {N}")
    print(f"  p_(N+1) = {pN1}")
    print(f"  q_min digits = {len(s)}")
    print(f"  first20 = {s[:20]}")
    print(f"  last20  = {s[-20:]}")
    print(f"  sha256[:16] = {h}")
    print(f"  bits(q_min) = {b.bit_length()}")
    print(f"  found as: {how}; {scanned} single Euclid steps scanned after the jump")
    if cert:
        a1, b1, a2, b2 = cert
        print(f"  CERTIFIED: Farey parents a1/b1 < L <= a/b <= U < a2/b2, a2*b1-a1*b2=1, a=a1+a2, b=b1+b2 "
              f"(bits b1={b1.bit_length()}, b2={b2.bit_length()})")
    else:
        print("  NOT CERTIFIED")
    print(f"  times: A_N {tA:.1f}s, reduce {tr:.1f}s, scan+cert {ts:.1f}s, digits {tdig:.1f}s, total {time.time()-t0:.1f}s", flush=True)
    return a, b, cert
