import os
from math import gcd, isqrt

# Primes below 1000 via a tiny sieve, grouped into chunks whose products
# let one C-implemented gcd per chunk locate the small factors present.
_sieve = bytearray(b"\x01") * 1000
_sieve[0] = _sieve[1] = 0
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * ((999 - _i * _i) // _i + 1)
PRIMES = [i for i in range(1000) if _sieve[i]]
del _sieve, _i

CHUNKS = []
for _j in range(0, len(PRIMES), 21):
    _group = PRIMES[_j : _j + 21]
    _prod = 1
    for _p in _group:
        _prod *= _p
    CHUNKS.append((_group, _prod))
PRIMORIAL = 1
for _group, _prod in CHUNKS:
    PRIMORIAL *= _prod
del _j, _group, _prod, _p

# Deterministic Miller-Rabin bases: (2, 7, 61) below 2^32, and the
# well-known seven-base set proven for every integer below 2^64.
BASES_SMALL = (2, 7, 61)
BASES_LARGE = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
THIRD = 1.0 / 3.0


def is_prime(n):
    d = n - 1
    s = ((d & -d).bit_length()) - 1
    d >>= s
    nm1 = n - 1
    for a in BASES_SMALL if n < 4294967296 else BASES_LARGE:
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


_PM1_CHUNKS = None


def pm1_factor(n):
    """Pollard p-1 with staged bounds 1000 / 5000 / 10000.  Each stage
    is one C-implemented modular exponentiation, so a stage costs far
    less than the Brent iterations it can save on a hard semiprime;
    checking the gcd between stages catches a factor before both
    prime factors turn up at once.  Returns a factor or None."""
    global _PM1_CHUNKS
    if _PM1_CHUNKS is None:
        limit = 10000
        sieve = bytearray(b"\x01") * (limit + 1)
        sieve[0] = sieve[1] = 0
        for i in range(2, 101):
            if sieve[i]:
                sieve[i * i :: i] = b"\x00" * ((limit - i * i) // i + 1)
        primes = [i for i in range(limit + 1) if sieve[i]]
        chunks = []
        previous = 1
        for bound in (1000, 5000, 10000):
            exponent = 1
            for p in primes:
                if p > bound:
                    break
                power = p
                while power * p <= bound:
                    power *= p
                exponent *= power
            chunks.append(exponent // previous)
            previous = exponent
        _PM1_CHUNKS = chunks
    a = 2
    for chunk in _PM1_CHUNKS:
        a = pow(a, chunk, n)
        g = gcd(a - 1, n)
        if g == n:
            return None
        if g > 1:
            return g
    return None


def pollard(n):
    """Brent's Pollard rho; deterministic start, retry with a new
    polynomial constant whenever a run collapses to the trivial factor.
    Once the search radius passes 1024 without a factor (so the smallest
    factor is probably large), one staged p-1 attempt is interleaved
    before the Brent search resumes where it left off."""
    c = 1
    y = 2 + (n % 89)
    pm1_done = n.bit_length() <= 40
    while True:
        x = y
        ys = y
        r = 1
        q = 1
        g = 1
        while g == 1:
            if r > 1024 and not pm1_done:
                pm1_done = True
                d = pm1_factor(n)
                if d is not None:
                    return d
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 128:
                    lim = 128
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                c += 1
                y += 1
                continue
        return g


def sigma_of(value, cache):
    hit = cache.get(value)
    if hit is not None:
        return hit
    n = value
    factors = {}
    g = gcd(n, PRIMORIAL)
    if g > 1:
        rest = g
        for group, prod in CHUNKS:
            if gcd(rest, prod) == 1:
                continue
            for p in group:
                if rest % p == 0:
                    e = 0
                    while n % p == 0:
                        n //= p
                        e += 1
                    factors[p] = e
                    while rest % p == 0:
                        rest //= p
                    if rest == 1:
                        break
            if rest == 1:
                break
    if n > 1:
        stack = [(n, 1)]
        while stack:
            m, mult = stack.pop()
            if m == 1:
                continue
            root = isqrt(m)
            if root * root == m:
                stack.append((root, mult * 2))
                continue
            if is_prime(m):
                factors[m] = factors.get(m, 0) + mult
                continue
            cube = round(m ** THIRD)
            if cube * cube * cube == m:
                stack.append((cube, mult * 3))
                continue
            d = pollard(m)
            stack.append((d, mult))
            stack.append((m // d, mult))
    total = 1
    for p, e in factors.items():
        if e == 1:
            total *= p + 1
        else:
            total *= (pow(p, e + 1) - 1) // (p - 1)
    cache[value] = total
    return total


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        nums = list(map(int, fh.read().split()))
    cache = {}
    out = [str(sigma_of(x, cache)) for x in nums[1 : 1 + nums[0]]]
    stem = name[:-3] if name.endswith(".in") else name.rsplit(".", 1)[0]
    path = "/output/" + stem + ".out"
    try:
        with open(path, "w") as fh:
            fh.write("\n".join(out) + "\n")
    except FileNotFoundError:
        os.makedirs("/output", exist_ok=True)
        with open(path, "w") as fh:
            fh.write("\n".join(out) + "\n")


main()
