"""Crack 128 Big Numbers: fastest Python factorer.

Reads /input/<id>.in (N then N integers, each 2..2^62-1) and writes the
prime factors of each, non-decreasing, one line per number, to
/output/<id>.out.  Falls back to stdin/stdout when no /input file exists
(the brief's local sample check).

Method: batch trial division by the primes below 1000 through one primorial
gcd per number, a deterministic Miller-Rabin test for < 2^64 (the seven
known bases), perfect-square splitting, then Pollard-Brent with batched
gcd (128 steps) and a deterministic polynomial ladder, so both grader runs
write identical bytes.
"""
import os
import sys
from math import gcd, isqrt


def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    return [i for i in range(limit) if sieve[i]]


SMALL = _primes_below(1000)
PRIMORIAL = 1
for _p in SMALL:
    PRIMORIAL *= _p

# Deterministic for every n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in BASES:
        a %= n
        if a == 0:
            continue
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


def _brent(n):
    """One non-trivial factor of composite n (Pollard-Brent, batched gcd)."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        m = 128
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # unlucky polynomial; deterministic next try


def _split(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    s = isqrt(n)
    if s * s == n:
        _split(s, out)
        _split(s, out)
        return
    d = _brent(n)
    _split(d, out)
    _split(n // d, out)


_FACTOR_CACHE = {}


def factor(n):
    cached = _FACTOR_CACHE.get(n)
    if cached is not None:
        return list(cached)
    original = n
    out = []
    # One gcd against the primorial tells us if any small prime divides n;
    # only then walk the list.  Most large primes skip the walk entirely.
    if gcd(n, PRIMORIAL) != 1:
        for p in SMALL:
            if p * p > n:
                break
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                break
    if n > 1:
        _split(n, out)
    out.sort()
    _FACTOR_CACHE[original] = tuple(out)
    return out


def solve(text):
    nums = [int(tok) for tok in text.split()]
    if not nums:
        return ""
    count = nums[0]
    values = nums[1:1 + count]
    return "\n".join(" ".join(map(str, factor(v))) for v in values) + "\n"


def main():
    in_dir = "/input"
    name = None
    if os.path.isdir(in_dir):
        for entry in sorted(os.listdir(in_dir)):
            if entry.endswith(".in"):
                name = entry
                break
    if name is None:
        sys.stdout.write(solve(sys.stdin.read()))
        return
    with open(os.path.join(in_dir, name), "r", encoding="ascii") as fh:
        answer = solve(fh.read())
    os.makedirs("/output", exist_ok=True)
    with open(os.path.join("/output", name[:-3] + ".out"), "w", encoding="ascii") as fh:
        fh.write(answer)


if __name__ == "__main__":
    main()
