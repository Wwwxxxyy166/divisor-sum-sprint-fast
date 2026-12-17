from math import gcd, isqrt
from os import listdir

# Sieve primes to 1000 and their product (primorial). One C-level gcd
# against the primorial strips every small prime factor at once, which
# disposes of smooth composites and leaves only large prime factors.
_bs = bytearray(b"\x01") * 1001
_bs[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _bs[_i]:
        _bs[_i * _i:: _i] = b"\x00" * ((1000 - _i * _i) // _i + 1)
PR = [i for i in range(2, 1001) if _bs[i]]
PM = 1
for _p in PR:
    PM *= _p


def is_prime(m):
    # Deterministic Miller-Rabin; base sets are exact below 2^64
    # (smaller sets used where their proven bound allows).
    if m < 4759123141:
        bases = (2, 7, 61)
    elif m < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = m - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        x = pow(a, d, m)
        if x == 1 or x == m - 1:
            continue
        for _ in range(s - 1):
            x = x * x % m
            if x == m - 1:
                break
        else:
            return False
    return True


def rho(m, y, r, c, rmax):
    """Pollard-Brent rho. Runs doubling segments while r <= rmax.

    Returns (d, y, r, c): d is a proper divisor of m, or None if the
    segment budget ran out, in which case (y, r, c) resumes the search.
    """
    while r <= rmax:
        x = y
        for _ in range(r):
            y = (y * y + c) % m
        k = 0
        while k < r:
            ys = y
            q = 1
            lim = r - k
            if lim > 128:
                lim = 128
            for _ in range(lim):
                y = (y * y + c) % m
                q = q * (x - y) % m
            g = gcd(q, m)
            if g > 1:
                if g == m:
                    # Batch overshot: replay it step by step.
                    g = 1
                    while g == 1:
                        ys = (ys * ys + c) % m
                        g = gcd(x - ys, m)
                    if g == m:
                        # This polynomial cycles mod m itself; restart.
                        return rho(m, 2, 1, c + 1, rmax)
                return g, y, r, c
            k += 128
        r <<= 1
    return None, y, r, c


_chunks = None


def pminus1(m):
    """Pollard p-1, staged to B = 500, 2000, 6000, 12000.

    pow() runs the exponentiation in C, so this cheaply splits a
    semiprime whenever p-1 (or q-1) is smooth enough, which is often.
    Returns a proper divisor or None. Tables are built lazily, only
    when a hard composite actually shows up.
    """
    global _chunks
    if _chunks is None:
        B = 12000
        bs = bytearray(b"\x01") * (B + 1)
        bs[0:2] = b"\x00\x00"
        for i in range(2, 110):
            if bs[i]:
                bs[i * i:: i] = b"\x00" * ((B - i * i) // i + 1)
        primes = [i for i in range(2, B + 1) if bs[i]]
        chunks = []
        prev = {}
        for bound in (500, 2000, 6000, 12000):
            exp = 1
            factors = []
            for p in primes:
                if p > bound:
                    break
                e = 1
                q = p
                while q * p <= bound:
                    q *= p
                    e += 1
                d = e - prev.get(p, 0)
                if d:
                    factors.append((p, d, p ** d))
                    exp *= p ** d
                    prev[p] = e
            chunks.append((exp, factors))
        _chunks = chunks
    a = 2
    for exp, factors in _chunks:
        prev_a = a
        a = pow(a, exp, m)
        g = gcd(a - 1, m)
        if g == 1:
            continue
        if g < m:
            return g
        # Both factors completed in this stage: replay it factor by
        # factor (splitting prime powers) to isolate just one.
        a = prev_a
        for p, d, pe in factors:
            before = a
            a = pow(a, pe, m)
            g = gcd(a - 1, m)
            if 1 < g < m:
                return g
            if g == m:
                a = before
                for _ in range(d):
                    a = pow(a, p, m)
                    g = gcd(a - 1, m)
                    if 1 < g < m:
                        return g
                    if g == m:
                        break
                return None
        return None
    return None


def collect(m, out):
    """Append the prime factors of m (all > 1000) to out."""
    while m > 1:
        if m <= 1000000:
            # No prime factor <= 1000, and m <= 1000^2, so m is prime.
            out.append(m)
            return
        r = isqrt(m)
        if r * r == m:
            collect(r, out)
            collect(r, out)
            return
        if is_prime(m):
            out.append(m)
            return
        # Hard composite: brief rho first (catches small factors),
        # then p-1, then resume rho with doubling segments.
        d, y, rseg, c = rho(m, 2, 1, 1, 256)
        if d is None:
            d = pminus1(m)
            if d is None:
                d = rho(m, y, rseg, c, 1 << 62)[0]
        collect(d, out)
        m //= d


def sigma(n):
    out = []
    m = n
    g = gcd(n, PM)
    if g > 1:
        for p in PR:
            if g == 1 or p * p > g:
                break
            if g % p == 0:
                while m % p == 0:
                    m //= p
                    out.append(p)
                while g % p == 0:
                    g //= p
        if g > 1:  # remaining g is prime
            while m % g == 0:
                m //= g
                out.append(g)
    if m > 1:
        collect(m, out)
    out.sort()
    s = 1
    i = 0
    while i < len(out):
        j = i + 1
        while j < len(out) and out[j] == out[i]:
            j += 1
        p = out[i]
        e = j - i
        s *= p + 1 if e == 1 else (p ** (e + 1) - 1) // (p - 1)
        i = j
    return s


def main():
    try:
        name = listdir("/input")[0]
    except Exception:
        name = None
    if name is None:
        import sys
        data = sys.stdin.buffer.read().split()
        vals = [int(x) for x in data[1:1 + int(data[0])]] if data else []
        sys.stdout.write("".join(f"{sigma(v)}\n" for v in vals))
        return
    data = open("/input/" + name, "rb").read().split()
    vals = [int(x) for x in data[1:1 + int(data[0])]]
    cache = {}
    lines = []
    for v in vals:
        r = cache.get(v)
        if r is None:
            r = cache[v] = sigma(v)
        lines.append(str(r))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    open("/output/" + out_name, "w").write("\n".join(lines) + "\n")


main()
