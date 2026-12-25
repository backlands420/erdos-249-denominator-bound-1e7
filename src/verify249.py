#!/usr/bin/env python3
"""Independent check for Erdos 249 certificate. Different totient method (smallest-prime-factor sieve in pure integers),
Horner numerator, and exact cross-multiplication check of the Farey parents. Usage: verify249.py cert.json"""
import sys, json
from gmpy2 import mpz
c = json.load(open(sys.argv[1])); N = c['N']
M = N + 1
spf = list(range(M + 1))
i = 2
while i * i <= M:
    if spf[i] == i:
        for j in range(i * i, M + 1, i):
            if spf[j] == j: spf[j] = i
    i += 1
phi = [0] * (M + 1); phi[1] = 1
for n in range(2, M + 1):
    p = spf[n]; m = n // p
    phi[n] = phi[m] * (p if m % p == 0 else p - 1)
# Horner: AN = sum phi(n) 2^(N-n)
acc = mpz(0)
for n in range(1, N + 1):
    acc = (acc << 1) + phi[n]
AN = acc
lo = 2 * AN + phi[N + 1]; hi = 2 * AN + 2 * (N + 2); D = mpz(1) << (N + 1)
a, b, cc, d = (mpz(x) for x in c['parents'])   # a/b and cc/d
if a * d > cc * b:  # order so that a/b < cc/d
    a, b, cc, d = cc, d, a, b
assert cc * b - a * d == 1, "not Farey neighbours"
assert a * D < lo * b, "lower parent not below enclosure"
assert hi * d < cc * D, "upper parent not above enclosure"
q = b + d
print("OK N=%d: any p/q in [S_N+phi(N+1)/2^(N+1), S_N+(N+2)/2^N] has q >= b+d (%d digits)" % (N, len(str(q))))
print("denominator lower bound has", len(str(q)), "decimal digits")
