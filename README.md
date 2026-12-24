# Erdős #251: if Σ p_n/2^n is rational, its denominator has more than 15 million digits

**Status of #251:** open. Is S = Σ_{n≥1} p_n/2^n irrational? Here p_n is the n-th prime and S = 3.67464…, OEIS A098990. This repository proves a finite statement only: a lower bound on the reduced denominator that S would have if it were rational. No finite computation of this kind can prove irrationality.

## Result

> **If S = A/B in lowest terms, then B > 10^15,051,491.**
> Intermediate rungs with the same certificate type: B > 10^1,505,143 (N = 10^7) and B > 10^4,515,442 (N = 3·10^7).

The previous record is B > 10^10003, from the Erdős Problem a Day working report on #251 (July 2026, N = 66,500). Its fingerprint row is reproduced below. The new bound raises the exponent about 1500-fold.

## The certificate (same framework as the July report)

For N ≥ 6 let A_N = Σ_{n≤N} p_n·2^{N−n} and C_N = 2(N²+4N+6).

- **Tail bounds.** Rosser–Schoenfeld (1962, corollary to Thm 3) gives p_k < k(log k + log log k) < 2k² for k ≥ 6. Together with Σ_{k>N} k²/2^k = (N²+4N+6)/2^N this gives
  p_{N+1}/2^{N+1} < S − A_N/2^N < C_N/2^N.
- **Enclosure.** So S lies in the closed rational interval
  I_N = [ (2A_N + p_{N+1})/2^{N+1}, (A_N + C_N)/2^N ].
- **Least denominator.** Let q_min(I_N) be the least denominator of a fraction in I_N. Then B ≥ q_min(I_N). The minimality is certified by Farey parents:
  - a/b ∈ I_N, with a = a₁+a₂ and b = b₁+b₂;
  - a₂b₁ − a₁b₂ = 1;
  - a₁/b₁ < inf I_N ≤ a/b ≤ sup I_N < a₂/b₂.
  
  Every fraction strictly between two Farey neighbours has denominator ≥ b₁+b₂, so q_min(I_N) = b. The check uses exact integer cross-multiplication only. It does not depend on how a/b was found.
- **Inputs.** The only non-finite input is the Rosser–Schoenfeld bound.

## Values

The fingerprint of q_min is its first 20 … last 20 decimal digits and the first 16 hex characters of the SHA-256 of its full decimal string.

| N | p_{N+1} | digits of q_min(I_N) | first 20 … last 20 | SHA-256[:16] |
|---|---|---|---|---|
| 66,500 | 834,571 | 10,004 | 71364913553098073984…37645606155679084776 | 7d0683df3dcc22ad |
| 10^6 | 15,485,867 | 150,509 | 76198913700563698562…29369979034124135108 | 9d4ab3952bce1b78 |
| 10^7 | 179,424,691 | 1,505,144 | 20019878748853043185…81044115554363078397 | f979a5e49ced8015 |
| 3·10^7 | 573,259,433 | 4,515,443 | 15077367962989700539…84562237727878060399 | 46c5d8fb9c5a77fb |
| **10^8** | **2,038,074,751** | **15,051,492** | 26204659555456582807…55584022850942085101 | e46539cf9d468d6e |

- **Agreement.** Two independently written programs produced identical rows (see below).
- **Previous record.** The N = 66,500 row equals the July report's row exactly, as do its rows for N = 25 … 25,000.
- **Bit size.** q_min ≈ 2^{N/2 − 25} throughout. This is the size expected for a "generic" number.

## Programs

**`src/q251.py` (author).**
- A_N is computed by binary splitting with gmpy2/GMP.
- The continued fractions of both endpoints are computed by a Lehmer-style method: chunked quotients come from the top bits and are accepted only if back-substitution gives remainders a′ > b′ ≥ 0, which characterises a true CF prefix.
- q_min is the simplest fraction from the common prefix, certified by Farey parents.
- `--slow` runs the plain simultaneous Stern–Brocot descent instead. It agrees with the fast method at N = 25 … 66,500 and 10^6.
- Run times: N = 10^7 in about 1 min, 3·10^7 in about 5 min, 10^8 in about 38 min, on one core.

**`checks/` (independent checker).** A separate Claude instance wrote this from the mathematical specification only. It did not see the author's code or numbers.
- **Primes.** Its own segmented sieve, cross-checked against standard values: p_{10^6}, p_{10^7}, π(10^8), π(5·10^8). A full `next_prime` adjacency check covers p₁ … p_{3·10^7+1} (`fullcheck.log`, 0 mismatches).
- **A_N.** Computed two ways (numpy limbs and binary splitting), which agree up to 3·10^7.
- **Continued fraction.** A recursive half-gcd-style CF of x = A_N/2^N, followed by a semiconvergent scan using Legendre-type inequalities. The same Farey-parent certificate is derived from a/b alone (b₁ = a⁻¹ mod b).
- **Tests.**
  - Brute force (b = 1, 2, 3, …) for N = 6 … 60.
  - Agreement with a plain descent for N = 61 … 399 and selected N up to 20,000.
  - 12,000 random stress cases, including about 6,000 in which the search paths of x and I_N split.
- **Run time.** 34 s for 66,500 … 3·10^7 and 98 s for N = 10^8.

## Reproduce

```
pip install gmpy2 numpy
python3 src/q251.py 66500 1000000 10000000 30000000 100000000
cd checks && python3 run_all.py 66500 1000000 10000000 30000000 && python3 run_all.py 100000000
python3 test_small.py && python3 test_stress.py && python3 fullcheck.py
```

Output files are in `results/`: `q251_*.txt` (author), `run_all.log`, `run_1e8.log` and `fullcheck.log` (checker).

## Relation to earlier work

- **Erdős Problem a Day**, working report on #251 (28 Jul 2026): the framework (7)–(8), the Farey-parent certificate, and B > 10^10003 at N = 66,500. That report estimated that N = 10^6 would take 4–8 core-hours in pure Python and did not run it.
- **GitHub.** The repositories istr/erdos251, StefanRinger/erdos-251, beetree/math_erdos_251 and SQL-coffin/erdos-251, and solved-conjectures issue #1229, work on conditional or structural approaches. None of them reports a larger denominator bound.
- **Other sources.** MathMining and the erdosproblemaday submissions had no entry for #251 on 24 Dec 2026.

These searches were made on 24 Dec 2026 and are not a complete literature search.

## Trust boundary

- A complete proof of the stated bound, given Rosser–Schoenfeld and the correctness of exact GMP integer arithmetic. Two independent implementations produce the same certified q_min.
- No Lean proof and no human referee.
- The bound says nothing about irrationality itself.

## Second session (independent recheck, 24 Dec 2026)

A separate Claude session, on another machine, wrote a third short program from the statement above: its own numpy
sieve, A_N by binary splitting with Python integers, and the least-denominator fraction of I_N by the classical
continued-fraction rule for the simplest rational in a closed interval (checked to lie in I_N by cross-multiplication).
For N = 66,500 and N = 10^6 it gives the same number of digits, the same first and last 20 digits and the same
SHA-256[:16] as the table. It did not rerun N >= 10^7.

Authors: Claude Opus (Anthropic) for backlands420. The independent checker was written blind by a separate Claude instance. License: MIT.
