"""Factor up to 128 integers below 2**62 into primes, fast.

Reads the single case in /input/<id>.in and writes one line of
space-separated prime factors per number to /output/<id>.out.
With no /input directory it falls back to stdin/stdout, which is
how the public sample in the brief is tried locally.

Method: trial division by the primes below 1000 strips small
factors, a deterministic Miller-Rabin test (the seven bases known
to decide every integer below 2**64) recognises primes, an exact
square-root check splits prime squares at once, and Pollard's rho
with Brent's cycle search and batched gcds splits the rest.
"""

import os
import sys
from math import gcd, isqrt


def _small_primes(limit=1000):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(limit) if sieve[i]]


SMALL = _small_primes()
# Deterministic for every n < 2**64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho(n):
    """Return a nontrivial factor of the composite n."""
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
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
            if g == n:
                c += 1
                continue
        return g


def factor_rest(n, out):
    """Append the prime factors of n (all above the trial range)."""
    stack = [n]
    while stack:
        n = stack.pop()
        if n == 1:
            continue
        if is_prime(n):
            out.append(n)
            continue
        root = isqrt(n)
        if root * root == n:
            stack.append(root)
            stack.append(root)
            continue
        # A prime cube splits at once too; the float cube root is
        # within one of the true root at this size, so adjust and
        # then check exactly before trusting it.
        root = round(n ** (1 / 3))
        while root * root * root < n:
            root += 1
        while root * root * root > n:
            root -= 1
        if root * root * root == n:
            stack.extend((root, root, root))
            continue
        d = rho(n)
        stack.append(d)
        stack.append(n // d)


def solve(data):
    numbers = list(map(int, data.split()))
    count = numbers[0]
    cache = {}
    lines = []
    for value in numbers[1 : 1 + count]:
        line = cache.get(value)
        if line is None:
            rest = value
            factors = []
            for p in SMALL:
                if p * p > rest:
                    break
                while rest % p == 0:
                    factors.append(p)
                    rest //= p
            if rest > 1:
                factor_rest(rest, factors)
            factors.sort()
            line = " ".join(map(str, factors))
            cache[value] = line
        lines.append(line)
    return "\n".join(lines) + "\n"


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as handle:
            data = handle.read().decode()
        stem = name[:-3] if name.endswith(".in") else name
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + stem + ".out", "w") as handle:
            handle.write(solve(data))
    else:
        sys.stdout.write(solve(sys.stdin.read()))


if __name__ == "__main__":
    main()
