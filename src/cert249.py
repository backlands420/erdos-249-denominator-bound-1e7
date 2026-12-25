#!/usr/bin/env python3
"""Erdos 249: if S = sum_{n>=1} phi(n)/2^n = p/q then q has at least X decimal digits.
Method A (this file): totient sieve + divide-and-conquer numerator + simplest fraction in the enclosure
via simultaneous continued fractions, output Farey parents. Usage: cert249.py N out.json"""
import sys, json, gmpy2
from gmpy2 import mpz
import numpy as np
N = int(sys.argv[1]); out = sys.argv[2]

def totients(M):
    phi = np.arange(M + 1, dtype=np.int64)
    sieve = np.ones(M + 1, dtype=bool); sieve[:2] = False
    for p in range(2, M + 1):
        if sieve[p]:
            sieve[2 * p::p] = False
            phi[p::p] -= phi[p::p] // p
    return phi
phi = totients(N + 1)
def A(l, r):  # sum_{n=l}^{r} phi(n) 2^(r-n)
    if l == r: return mpz(int(phi[l]))
    m = (l + r) // 2
    return (A(l, m) << (r - m)) + A(m + 1, r)
AN = A(1, N)                 # S_N = AN / 2^N
D = mpz(1) << (N + 1)        # common denominator 2^(N+1)
# lower tail >= phi(N+1)/2^(N+1) ; upper tail <= sum_{n>N} n/2^n = (N+2)/2^N
lo = 2 * AN + int(phi[N + 1])          # over D
hi = 2 * AN + 2 * (N + 2)              # over D
assert lo < hi
# simultaneous continued fractions of lo/D and hi/D
n1, d1, n2, d2 = lo, D, hi, D
h0, k0, h1, k1 = mpz(1), mpz(0), mpz(0), mpz(1)   # convergents h_{-1}/k_{-1}=1/0, h_{-2}/k_{-2}=0/1 shift
# we keep (hm1,km1)= previous, (hm2,km2)=before
hm1, km1, hm2, km2 = mpz(1), mpz(0), mpz(0), mpz(1)
terms = 0
while True:
    t1, r1 = gmpy2.f_divmod(n1, d1); t2, r2 = gmpy2.f_divmod(n2, d2)
    if t1 != t2 or r1 == 0 or r2 == 0: break
    hm1, hm2 = t1 * hm1 + hm2, hm1
    km1, km2 = t1 * km1 + km2, km1
    n1, d1, n2, d2 = d1, r1, d2, r2
    terms += 1
# terms differ at position `terms`: t1 < t2 (lo<hi) -> simplest fraction uses t1+1 (or the semi-convergent)
t = min(t1, t2) + 1
# fractions between parents: previous convergent (hm1,km1) and candidate (t*hm1+hm2, t*km1+km2) ;
# Farey parents of the simplest fraction x=(t*hm1+hm2)/(t*km1+km2) are (hm1/km1) and ((t-1)*hm1+hm2)/((t-1)*km1+km2)
ph, pk = hm1, km1
qh, qk = (t - 1) * hm1 + hm2, (t - 1) * km1 + km2
xh, xk = ph + qh, pk + qk
if ph*qk > qh*pk: ph, pk, qh, qk = qh, qk, ph, pk   # order so that first/second < second/first? keep a/b < c/d
res = dict(N=N, terms=terms, parents=[str(ph), str(pk), str(qh), str(qk)], simplest_den_digits=len(str(xk)))
json.dump(res, open(out, 'w'))
print(N, "terms", terms, "den digits of simplest", len(str(xk)))
