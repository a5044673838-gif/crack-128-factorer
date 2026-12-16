"""Fast prime factorization of up to 128 integers below 2^62.

Strategy, per number:
  1. Strip prime factors below 1000.  One gcd against the primorial
     (product of all those primes) decides whether any of them divides
     the number; only then are the individual primes tested, chunk by
     chunk.  Large primes and hard semiprimes pay for a single gcd
     instead of 168 trial divisions.
  2. A residual below 1009**2 with no factor below 1000 is prime.
     Larger residuals get a deterministic Miller-Rabin test: small
     proven base sets for smaller ranges and the seven bases known to
     decide every integer below 2**64 for the rest.
  3. Composite residuals are split with Pollard's rho using Brent's
     cycle search and a gcd every 128 steps; perfect squares are
     caught first with an integer square root.  The rho parameters
     are fixed (start 2, polynomial x*x + c for c = 1, 2, ... on
     retry), so repeated runs write identical bytes.

Input/output follow the grader contract: read the single .in file in
$MAKEFUN_INPUT_DIR (default /input) and write the matching .out file
in $MAKEFUN_OUTPUT_DIR (default /output).  When no input file exists
(local sample testing), read stdin and write stdout instead.
"""

import os
import sys
from math import gcd, isqrt, prod


def _primes_below_1000():
    sieve = bytearray(b"\x01") * 1000
    sieve[0:2] = b"\x00\x00"
    for i in range(2, 32):
        if sieve[i]:
            sieve[i * i:1000:i] = b"\x00" * len(range(i * i, 1000, i))
    return [i for i in range(1000) if sieve[i]]


_SMALL = _primes_below_1000()
_PRIMORIAL = prod(_SMALL)
# Chunks of 16 small primes with their products, for the extraction
# pass that runs only when the primorial gcd found a small factor.
_CHUNKS = [
    (prod(_SMALL[i:i + 16]), _SMALL[i:i + 16])
    for i in range(0, len(_SMALL), 16)
]

# Miller-Rabin base sets, each proven deterministic on its range.
_BASES_SMALL = (2, 7, 61)                 # n < 4,759,123,141
_BASES_MID = (2, 3, 5, 7, 11)             # n < 2,152,302,898,747
_BASES_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)  # n < 2**64


def _is_prime(n):
    """Deterministic primality for n < 2**64 (n odd, no factor < 1000)."""
    if n < 4759123141:
        bases = _BASES_SMALL
    elif n < 2152302898747:
        bases = _BASES_MID
    else:
        bases = _BASES_BIG
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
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


def _rho(n):
    """Return a nontrivial factor of composite n (Pollard-Brent)."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            if r >= 4:
                for _ in range(r >> 2):
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
            else:
                for _ in range(r):
                    y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                steps = r - k
                if steps > 128:
                    steps = 128
                # Eight differences per q reduction: fewer big-int
                # mods in the hot loop (benchmarked ~6% faster than
                # reducing q at every step).
                i = 0
                while i + 7 < steps:
                    y = (y * y + c) % n
                    d1 = x - y
                    y = (y * y + c) % n
                    d2 = x - y
                    y = (y * y + c) % n
                    d3 = x - y
                    y = (y * y + c) % n
                    d4 = x - y
                    y = (y * y + c) % n
                    d5 = x - y
                    y = (y * y + c) % n
                    d6 = x - y
                    y = (y * y + c) % n
                    d7 = x - y
                    y = (y * y + c) % n
                    q = q * d1 * d2 * d3 * d4 * d5 * d6 * d7 * (x - y) % n
                    i += 8
                while i < steps:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    i += 1
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            # The batch caught both factors at once; replay it slowly.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def _split(n, out):
    """Append prime factors of n; n > 1 has no prime factor below 1000."""
    if n < 1018081 or _is_prime(n):  # 1009**2: residual must be prime
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        _split(r, out)
        _split(r, out)
        return
    d = _rho(n)
    _split(d, out)
    _split(n // d, out)


def _factor_line(x):
    out = []
    n = x
    if gcd(n, _PRIMORIAL) > 1:
        for chunk_product, chunk_primes in _CHUNKS:
            if n == 1:
                break
            if gcd(n, chunk_product) > 1:
                for p in chunk_primes:
                    while n % p == 0:
                        out.append(p)
                        n //= p
    if n > 1:
        _split(n, out)
    out.sort()
    return " ".join(map(str, out))


def _solve(nums):
    count = nums[0]
    cache = {}
    lines = []
    for x in nums[1:1 + count]:
        line = cache.get(x)
        if line is None:
            line = _factor_line(x)
            cache[x] = line
        lines.append(line)
    return "\n".join(lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        files = os.listdir(in_dir)
    except OSError:
        files = []
    name = None
    for f in files:
        if f.endswith(".in"):
            name = f
            break
    if name is None and files:
        name = files[0]
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as fh:
            nums = list(map(int, fh.read().split()))
        text = _solve(nums)
        os.makedirs(out_dir, exist_ok=True)
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(text)
    else:
        data = sys.stdin.buffer.read()
        if data.split():
            sys.stdout.write(_solve(list(map(int, data.split()))))


if __name__ == "__main__":
    main()
