"""Fastest Python factorer for up to 128 integers below 2^62.

Strategy, tuned for CPU time in pure Python:
  * one primorial gcd per number strips every prime factor <= 1000
    (a single C-level gcd instead of 168 Python trial divisions);
  * deterministic Miller-Rabin (Sinclair's 7 bases, proven below 2^64,
    with smaller proven base sets for smaller residuals) separates
    primes from composites, so Pollard-Brent only runs on composites;
  * perfect squares / cubes are caught with isqrt / cbrt before rho
    (a squared prime near 2^31 would otherwise be rho's worst case);
  * Pollard-Brent with batch gcd: differences are accumulated into a
    product q that is reduced mod n only every 8 steps, the inner
    loops are unrolled, and gcd(q, n) runs every 256 steps (measured
    faster than 64/128 on a mixed local benchmark);
  * duplicate inputs are answered from a cache.
Everything is deterministic: fixed polynomial x^2 + c (c = 1, 3, 5, ...
only as a fallback if a split ever degenerates), fixed bases, no clock,
no randomness, no network.
"""

from math import cbrt, gcd, isqrt
from os import environ, listdir

# --- primes up to 1000 and their product (the primorial) -------------------
_sieve = bytearray(b"\x01") * 1001
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * len(_sieve[_i * _i :: _i])
PRIMES = [i for i in range(2, 1001) if _sieve[i]]
PRIMORIAL = 1
for _p in PRIMES:
    PRIMORIAL *= _p
del _sieve, _i, _p

# Distinct small prime factors of each primorial gcd seen so far.
_gcd_factors = {}


def small_factors(g):
    """Distinct prime factors of g (all <= 1000), cached by g."""
    hit = _gcd_factors.get(g)
    if hit is not None:
        return hit
    out = []
    rest = g
    for p in PRIMES:
        if p * p > rest:
            break
        if rest % p == 0:
            out.append(p)
            rest //= p
            if rest == 1:
                break
    if rest > 1:
        out.append(rest)  # prime <= 1000
    out = tuple(out)
    _gcd_factors[g] = out
    return out


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^62 (n odd, no factor <= 1000
    unless n itself is small; callers strip small factors first)."""
    if n < 4294967296:  # < 2^32: bases 2, 7, 61 are proven
        bases = (2, 7, 61)
    elif n < 2152302898747:  # first 5 prime bases are proven
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:  # first 6 prime bases are proven
        bases = (2, 3, 5, 7, 11, 13)
    else:  # Sinclair's 7 bases, proven for every n < 2^64
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def brent(n):
    """One nontrivial factor of composite n via Pollard-Brent."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 2
        while g == 1:
            x = y
            # Advance y by r steps (unrolled); no gcd work here.
            i = 0
            while i + 8 <= r:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                i += 8
            while i < r:
                y = (y * y + c) % n
                i += 1
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 256 if r - k > 256 else r - k
                i = 0
                # Accumulate prod(x - y) into q, reducing mod n every
                # 8 steps instead of every step.
                while i + 8 <= lim:
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                    i += 8
                while i < lim:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    i += 1
                g = gcd(q, n)
                k += 256
            r <<= 1
        if g != n:
            return g
        # Batch overshot: replay the last batch one step at a time.
        while True:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
        if g != n:
            return g
        c += 2  # degenerate polynomial for this n; try the next one


def factor_residual(n, out):
    """Append the prime factors of n (all > 1000) to out, unsorted."""
    while True:
        if n == 1:
            return
        s = isqrt(n)
        if s * s == n:
            sub = []
            factor_residual(s, sub)
            out.extend(sub)
            out.extend(sub)
            return
        r = int(cbrt(n))
        while (r + 1) * (r + 1) * (r + 1) <= n:
            r += 1
        while r * r * r > n:
            r -= 1
        if r * r * r == n and r > 1:
            sub = []
            factor_residual(r, sub)
            out.extend(sub)
            out.extend(sub)
            out.extend(sub)
            return
        if n <= 1022116 or is_prime(n):
            # <= 1009*1013 with no factor <= 1000 must be prime.
            out.append(n)
            return
        d = brent(n)
        factor_residual(d, out)
        n //= d


def factor_line(x):
    """Prime factors of x as one space-separated line."""
    n = x
    factors = []
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in small_factors(g):
            while n % p == 0:
                factors.append(p)
                n //= p
    if n > 1:
        rest = []
        factor_residual(n, rest)
        rest.sort()
        factors.extend(rest)
    return " ".join(map(str, factors))


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = listdir(in_dir)[0]
    with open(in_dir + "/" + name, "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    cache = {}
    lines = []
    for token in data[1 : 1 + count]:
        x = int(token)
        line = cache.get(x)
        if line is None:
            line = factor_line(x)
            cache[x] = line
        lines.append(line)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(out_dir + "/" + out_name, "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


main()
