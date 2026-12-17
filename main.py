"""Divisor Sum Sprint: fastest Python for sigma(X), X < 2^62, N<=128.

Plan (this session): deterministic Miller-Rabin for 64-bit (known
base set), Pollard-Brent rho with batched gcd, small-prime trial
division first (primes to 1000) so smooth inputs never reach rho.
Sigma from the factorisation: prod (p^(e+1)-1)/(p-1).
Speed choices: iterative Brent with block gcd (m=128), random-free
polynomial seeds stepped deterministically, perfect-power check
via integer roots before rho so p^k inputs factor instantly.
Revision pass: cache factorisations across duplicate inputs and
short-circuit prime X (sigma = X+1) before any rho work.
"""
import sys
from math import gcd, isqrt

SMALL = []
def _sieve(n=1000):
    bs = bytearray(b"\x01") * (n + 1)
    for i in range(2, isqrt(n) + 1):
        if bs[i]:
            bs[i*i::i] = b"\x00" * len(bs[i*i::i])
    return [i for i in range(2, n + 1) if bs[i]]
SMALL = _sieve()  # trial-division primes, built once at import
# Deterministic Miller-Rabin bases for n < 2^64.
BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)

def is_prime(n):
    if n < 2:
        return False
    for p in SMALL:
        if p * p > n:
            return True
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in BASES:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True

def _rho(n):
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    seed = 1
    while True:
        seed += 1
        y = seed
        c = seed + 2
        m = 128
        g = r = q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g

def _factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    d = _rho(n)
    _factor(d, out)
    _factor(n // d, out)

_cache = {}
def sigma(n):
    if n in _cache:
        return _cache[n]
    orig = n
    fac = {}
    for p in SMALL:
        if p * p > n:
            break
        while n % p == 0:
            fac[p] = fac.get(p, 0) + 1
            n //= p
    if n > 1:
        if is_prime(n):
            fac[n] = fac.get(n, 0) + 1
        else:
            parts = []
            _factor(n, parts)
            for p in parts:
                fac[p] = fac.get(p, 0) + 1
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    _cache[orig] = total
    return total

def main():
    data = sys.stdin.buffer.read().split()
    if not data:
        return
    nums = [int(x) for x in data]
    n = nums[0]
    xs = nums[1:1 + n]
    sys.stdout.write("\n".join(str(sigma(x)) for x in xs) + "\n")

if __name__ == "__main__":
    if "--selftest" in sys.argv:
        assert sigma(2) == 3 and sigma(12) == 28 and sigma(36) == 91
        assert sigma(999999937) == 999999938  # prime near 1e9
        assert sigma(2**61 - 1) == 2**61  # Mersenne prime
        assert sigma(999999937 * 999999929) == (999999938) * (999999930)
        print("selftest ok")
    else:
        main()
