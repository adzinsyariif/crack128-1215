import os
import sys
from math import gcd, isqrt


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i in range(2, limit + 1) if sieve[i]]


_SMALL = _primes_upto(1000)
_PRIMORIAL = 1
for _p in _SMALL:
    _PRIMORIAL *= _p

# Deterministic Miller-Rabin bases for n < 2**64.
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
# Deterministic for n < 2**32.
_BASES_32 = (2, 7, 61)
# First prime bases, deterministic below the smallest strong pseudoprime
# to that many prime bases (2152302898747 for five, 3474749660383 for six).
_BASES_5 = (2, 3, 5, 7, 11)
_BASES_6 = (2, 3, 5, 7, 11, 13)


def is_prime(n):
    if n < 2:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    if n < 4294967296:
        bases = _BASES_32
    elif n < 2152302898747:
        bases = _BASES_5
    elif n < 3474749660383:
        bases = _BASES_6
    else:
        bases = _BASES_64
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True


_PM_CHUNKS = None


def _pm_chunks():
    """Exponent chunks for Pollard p-1 stages B=1000, 2000, 3000, 4000.

    Chunk i is the ratio of the stage exponents for B=(i+1)*1000 and
    B=i*1000, where a stage exponent is the product of the largest prime
    powers up to B.  Each prime power q = p**e <= 4000 contributes one
    factor p to chunk (q-1)//1000.
    """
    global _PM_CHUNKS
    if _PM_CHUNKS is None:
        chunks = [1, 1, 1, 1]
        for p in _primes_upto(4000):
            q = p
            while q <= 4000:
                chunks[(q - 1) // 1000] *= p
                if q > 4000 // p:
                    break
                q *= p
        _PM_CHUNKS = chunks
    return _PM_CHUNKS


def _pm1_advance(n, a, lo, hi):
    """Raise a through p-1 exponent chunks lo:hi, checking gcd each chunk.

    Returns (a, factor) with factor None when no chunk split n.  The
    built-in pow does the exponentiation in C, so a stage whose exponent
    has ~1400 bits costs far less than the rho steps it can save when
    the order of a modulo a prime factor of n is smooth.
    """
    for e in _pm_chunks()[lo:hi]:
        a = pow(a, e, n)
        g = gcd(a - 1, n)
        if 1 < g < n:
            return a, g
        if g == n:
            return a, None
    return a, None


def _rho(n):
    """Split composite n: Brent rho, with p-1 stages interleaved.

    Rho rounds run first, so a small factor is found cheaply; only when
    the round size passes 256 (then 2048) does a p-1 stage run, since by
    then the smallest factor is probably large enough that rho is the
    expensive part.
    """
    c = 1
    pm_a = 2
    pm_stage = 0
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        ys = y
        m = 128
        while g == 1:
            if pm_stage == 0 and r > 256:
                pm_stage = 1
                pm_a, d = _pm1_advance(n, pm_a, 0, 1)
                if d is not None:
                    return d
            elif pm_stage == 1 and r > 2048:
                pm_stage = 2
                pm_a, d = _pm1_advance(n, pm_a, 1, 4)
                if d is not None:
                    return d
            x = y
            if r >= 8:
                for _ in range(r // 8):
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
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
                block = m if m < r - k else r - k
                if block == m:
                    for _ in range(m // 8):
                        y = (y * y + c) % n
                        q = (q * (x - y)) % n
                        y = (y * y + c) % n
                        q = (q * (x - y)) % n
                        y = (y * y + c) % n
                        q = (q * (x - y)) % n
                        y = (y * y + c) % n
                        q = (q * (x - y)) % n
                        y = (y * y + c) % n
                        q = (q * (x - y)) % n
                        y = (y * y + c) % n
                        q = (q * (x - y)) % n
                        y = (y * y + c) % n
                        q = (q * (x - y)) % n
                        y = (y * y + c) % n
                        q = (q * (x - y)) % n
                else:
                    for _ in range(block):
                        y = (y * y + c) % n
                        q = (q * (x - y)) % n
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
        c += 1


def _factor_into(n, out):
    stack = [n]
    while stack:
        n = stack.pop()
        if n == 1:
            continue
        g = gcd(n, _PRIMORIAL)
        if g > 1:
            for p in _SMALL:
                if g % p == 0:
                    while n % p == 0:
                        out.append(p)
                        n //= p
                    while g % p == 0:
                        g //= p
                    if g == 1 or n == 1:
                        break
            if n == 1:
                continue
        r = isqrt(n)
        if r * r == n:
            stack.append(r)
            stack.append(r)
            continue
        r = round(n ** (1 / 3))
        while (r + 1) ** 3 <= n:
            r += 1
        while r ** 3 > n:
            r -= 1
        if r > 1 and r ** 3 == n:
            stack.append(r)
            stack.append(r)
            stack.append(r)
            continue
        if is_prime(n):
            out.append(n)
            continue
        d = _rho(n)
        stack.append(d)
        stack.append(n // d)


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    xs = nums[1:1 + nums[0]]
    cache = {}
    lines = []
    for x in xs:
        line = cache.get(x)
        if line is None:
            factors = []
            _factor_into(x, factors)
            factors.sort()
            line = " ".join(map(str, factors))
            cache[x] = line
        lines.append(line)
    return "\n".join(lines) + "\n"


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        stem = name[:-3] if name.endswith(".in") else name
        result = solve(data)
        with open("/output/" + stem + ".out", "w") as f:
            f.write(result)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
