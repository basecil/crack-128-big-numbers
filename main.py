"""Factor up to 128 integers (<= 2^62-1) as fast as pure Python allows.

Pipeline: primorial-GCD small-factor strip, deterministic Miller-Rabin,
Pollard p-1 stage, then simultaneous Brent rho over groups of the
remaining composites (CRT batching). See README.md for details.
"""

import os
from math import gcd, isqrt, prod

# Primes up to 2000. _PRIMORIAL (primes below 1000) strips every small
# factor with a single gcd per number. _P1_EXP is lcm(1..2000) as an
# exponent for a Pollard p-1 stage: pow(2, _P1_EXP, n) catches any prime
# factor p of n whose p-1 is 2000-smooth, at C speed.
def _sieve(limit):
    bs = bytearray(b"\x01") * limit
    bs[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if bs[i]:
            bs[i * i::i] = b"\x00" * len(bs[i * i::i])
    return [i for i in range(limit) if bs[i]]

_PRIMES = _sieve(2001)
_SMALL = [p for p in _PRIMES if p < 1000]
_PRIMORIAL = prod(_SMALL)
_P1_EXP = 1
for _p in _PRIMES:
    _pe = _p
    while _pe * _p <= 2000:
        _pe *= _p
    _P1_EXP *= _pe

# Deterministic Miller-Rabin bases for n < 2^64.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    # n odd, > 1, no prime factor below 1000.
    if n < 1000000:
        return True
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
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


def _rho(n):
    # Brent's cycle search with batched gcd, for a single composite.
    if n % 2 == 0:
        return 2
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
                lim = 128 if r - k > 128 else r - k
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
                continue
        return g


def _batch_rho(nums):
    # Simultaneous Brent search for several composites at once: iterate
    # y = y*y + 1 modulo N = product(nums). Modulo each n in nums this is
    # exactly that number's own rho walk (same seed, same polynomial), so
    # one walk advances every search; a batched gcd against N tells when
    # some component has collided, and per-component gcds extract which.
    # Solved components drop out of N, shrinking the modulus as we go.
    pending = list(nums)
    found = {}
    modulus = prod(pending)
    y = 2
    r = 1
    while pending:
        x = y
        for _ in range(r):
            y = (y * y + 1) % modulus
        k = 0
        while k < r and pending:
            q = 1
            lim = 128 if r - k > 128 else r - k
            for _ in range(lim):
                y = (y * y + 1) % modulus
                q = q * (x - y) % modulus
            k += 128
            if gcd(q, modulus) == 1:
                continue
            still = []
            for n in pending:
                g = gcd(q, n)
                if g == 1:
                    still.append(n)
                elif g == n:
                    found[n] = _rho(n)
                else:
                    found[n] = g
            if len(still) < len(pending):
                pending = still
                if pending:
                    modulus = prod(pending)
                    y %= modulus
                    x %= modulus
        r <<= 1
        if r > 1 << 22:
            for n in pending:
                found[n] = _rho(n)
            break
    return found


def _resolve(val, out, comps):
    # Append prime factors of val to out; collect composite remainders
    # that still need splitting into comps. val has no factor below 1000.
    stack = [val]
    while stack:
        v = stack.pop()
        if v == 1:
            continue
        root = isqrt(v)
        if root * root == v:
            stack.append(root)
            stack.append(root)
        elif _is_prime(v):
            out.append(v)
        else:
            comps.append(v)


def _factor_all(nums):
    results = [None] * len(nums)
    cache = {}
    todo = []  # [index, remainder, factors, original]
    for idx, n in enumerate(nums):
        hit = cache.get(n)
        if hit is not None:
            results[idx] = hit
            continue
        out = []
        m = n
        g = gcd(m, _PRIMORIAL)
        if g > 1:
            for p in _SMALL:
                if g % p == 0:
                    while m % p == 0:
                        out.append(p)
                        m //= p
                    while g % p == 0:
                        g //= p
                    if g == 1:
                        break
        todo.append([idx, m, out, n])

    pending = []  # (todo position, composite value)
    for pos, entry in enumerate(todo):
        comps = []
        _resolve(entry[1], entry[2], comps)
        for v in comps:
            pending.append((pos, v))

    while pending:
        uniq = list(dict.fromkeys(v for _, v in pending))
        splits = {}
        rest = []
        for v in uniq:
            # Pollard p-1 first on large composites: cheap in C, and a
            # hit saves a whole rho walk.
            if v > 1 << 44:
                g = gcd(pow(2, _P1_EXP, v) - 1, v)
                if 1 < g < v:
                    splits[v] = g
                    continue
            rest.append(v)
        for i in range(0, len(rest), 6):
            group = rest[i:i + 6]
            if len(group) == 1:
                splits[group[0]] = _rho(group[0])
            else:
                splits.update(_batch_rho(group))
        new_pending = []
        for pos, v in pending:
            d = splits[v]
            out = todo[pos][2]
            comps = []
            _resolve(d, out, comps)
            _resolve(v // d, out, comps)
            for cv in comps:
                new_pending.append((pos, cv))
        pending = new_pending

    for idx, _m, out, n in todo:
        out.sort()
        results[idx] = out
        cache[n] = out
    return results


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        data = fh.read().split()
    nums = list(map(int, data[1:]))
    lines = [" ".join(map(str, f)) for f in _factor_all(nums)]
    out_name = name.rsplit(".", 1)[0] + ".out"
    with open("/output/" + out_name, "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
