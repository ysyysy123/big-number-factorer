import os
from math import gcd, isqrt

# Deterministic Miller-Rabin bases for n < 2^64.
_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
# Product of the odd primes up to 47, for one-gcd small-factor screening.
_SMALL = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
_PRIMORIAL = 1
for _p in _SMALL:
    _PRIMORIAL *= _p


def _is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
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


def _brent(n):
    """Return a nontrivial factor of composite n (Pollard-Brent)."""
    if n % 2 == 0:
        return 2
    y, c, m = 2, 1, 128
    while True:
        g = r = q = 1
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
        c += 1
        y = 2


def _factor(n, out):
    if n == 1:
        return
    if _is_prime(n):
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        _factor(r, out)
        _factor(r, out)
        return
    d = _brent(n)
    _factor(d, out)
    _factor(n // d, out)


def factorize(n):
    out = []
    while n % 2 == 0:
        out.append(2)
        n //= 2
    while n > 1:
        g = gcd(n, _PRIMORIAL)
        if g == 1:
            break
        for p in _SMALL:
            while n % p == 0:
                out.append(p)
                n //= p
    if n > 1:
        _factor(n, out)
    out.sort()
    return out


def main():
    names = os.listdir('/input')
    src = '/input/' + names[0]
    with open(src, 'rb') as f:
        data = f.read().split()
    nums = [int(t) for t in data[1:]]
    cache = {}
    lines = []
    for n in nums:
        s = cache.get(n)
        if s is None:
            s = ' '.join(map(str, factorize(n)))
            cache[n] = s
        lines.append(s)
    dst = '/output/' + names[0].rsplit('.', 1)[0] + '.out'
    with open(dst, 'w') as f:
        f.write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
