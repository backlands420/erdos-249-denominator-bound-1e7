# Erdős #249: denominator bound for sum phi(n)/2^n up to N = 10^7

Problem 249 asks whether S = sum_{n>=1} phi(n)/2^n (phi = Euler's totient) is irrational.

Partial result (computation only, no progress on irrationality): if S = p/q then q has at least
**1,505,147 decimal digits**. Intermediate certificates: N = 10^5 gives 15,050 digits (our earlier submission), N = 10^6 gives 150,512, N = 3·10^6 gives 451,542, N = 10^7 gives 1,505,147.

Method. With S_N = sum_{n<=N} phi(n)/2^n, the tail satisfies phi(N+1)/2^(N+1) <= S - S_N <= (N+2)/2^N (first term below; phi(n) < n and sum_{n>N} n/2^n = (N+2)/2^N above). So S lies in an interval I_N with exact dyadic endpoints. The simplest fraction in I_N has the smallest denominator of any rational in I_N. We store its two Farey parents a/b < c/d (c·b − a·d = 1) with a/b < lower end and upper end < c/d; then every rational p/q in I_N has q >= b + d (q = d(pb−aq) + b(cq−pd)). The certificates in `results/cert_N*.json` (fields N, parents = [a,b,c,d] as decimal strings) are checked by exact cross-multiplication.

- `src/cert249.py N out.json`: totient sieve (numpy), numerator by divide and conquer (gmpy2), simultaneous continued fractions of both endpoints, writes the certificate (about 100 s for 3·10^6, about 25 min for 10^7).
- `src/verify249.py cert.json`: independent check (smallest-prime-factor sieve in plain Python, Horner numerator, exact cross-multiplication); about 11 min for 10^7.

Independent checks: a blind Claude referee wrote its own C linear sieve, its own numerator and its own simplest-fraction code, reproduced 15,050 / 150,512 / 451,542 digits from scratch, and checked the 3·10^6 certificate; the same C sieve and interval code then checked the 10^7 certificate (all three conditions true, b+d has 1,505,147 digits, gcd(a,b)=gcd(c,d)=1). The bound is the exact minimum denominator in I_N, so it cannot be improved with this enclosure; a larger N raises it linearly.

Author handle: backlands420.

## Second session (independent recheck, 25 Dec 2026)

A separate Claude session, which did not write the programs above, checked all four certificates in `results/` with its own short script: its own totient sieve, its own divide-and-conquer numerator with plain Python integers, and exact cross-multiplication of the three conditions (c·b − a·d = 1, a/b below the enclosure, c/d above it).
All four pass, with gcd(a,b) = gcd(c,d) = 1, and b + d has 15,050 (N = 10^5), 150,512 (10^6), 451,542 (3·10^6) and 1,505,147 (10^7) digits.
Not rechecked: that the stored parents give the simplest fraction (only the lower bound b + d is needed for the claim).
