#!/usr/bin/env python3
"""Fast exact factorer for up to 128 integers below 2^62.

Method
------
* Small factors are stripped in bulk with primorial gcd chunks
  (one C-level gcd per chunk instead of a Python trial-division loop).
* Primality is decided by the deterministic 7-base Miller-Rabin set
  valid for every n < 2^64, using the built-in modular pow().
* Perfect squares / cubes / fifth powers are split by integer roots,
  so prime powers never reach Pollard-Rho.
* Large remaining composites first get a Pollard p-1 stage
  (B = 5000): pow() runs the whole exponentiation in C, and for a
  ~31-bit factor p-1 is 5000-smooth often enough to split roughly
  a third of balanced semiprimes for ~1.5 ms each.
* The rest are split with Brent's Pollard-Rho (batch gcd every
  128 steps).  When many large composites are pending they are
  split in parallel across the available CPUs, since each rho
  search is independent; small batches stay in-process.
"""

import os
import sys
from math import gcd, isqrt

# ---------------------------------------------------------------- primes

def _sieve(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if flags[i]:
            step = i
            start = i * i
            flags[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i, f in enumerate(flags) if f]


_SMALL_PRIMES = _sieve(1000)

# Primorial chunks: product of consecutive small primes, each chunk
# kept below 2**128 so gcd(chunk, n) stays a cheap C operation.
_CHUNKS = []
_chunk = 1
_chunk_primes = []
for _p in _SMALL_PRIMES:
    if _chunk.bit_length() + _p.bit_length() > 128:
        _CHUNKS.append((_chunk, _chunk_primes))
        _chunk = 1
        _chunk_primes = []
    _chunk *= _p
    _chunk_primes.append(_p)
if _chunk_primes:
    _CHUNKS.append((_chunk, _chunk_primes))


def _strip_small(n, out):
    """Append prime factors <= 1000 of n to out; return the rest."""
    for chunk, primes in _CHUNKS:
        if n == 1:
            break
        g = gcd(n, chunk)
        if g == 1:
            continue
        for p in primes:
            if g == 1:
                break
            if g % p == 0:
                while n % p == 0:
                    n //= p
                    out.append(p)
                while g % p == 0:
                    g //= p
        # Any prime factor of the chunk still dividing n was handled
        # above; a leftover g > 1 cannot occur because g's prime
        # factors are a subset of the chunk's primes.
    return n


# ------------------------------------------------------------- primality

# Deterministic for n < 2**64 (well-known 7-base set).
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


# ---------------------------------------------------------- perfect powers

def _iroot(n, k):
    """floor(n ** (1/k)) for small k, exact."""
    if n < 2:
        return n
    x = int(round(n ** (1.0 / k)))
    if x < 1:
        x = 1
    while pow(x + 1, k) <= n:
        x += 1
    while pow(x, k) > n:
        x -= 1
    return x


# ------------------------------------------------------------ splitting

def _lcm_exponent(limit):
    """lcm(1..limit) as one int: the Pollard p-1 stage-1 exponent."""
    exp = 1
    for prime in _sieve(limit):
        power = prime
        while power * prime <= limit:
            power *= prime
        exp *= power
    return exp


_P_MINUS_1_EXP = _lcm_exponent(5000)


def _pollard_p_minus_1(n):
    """Proper factor of n, or None.  Cheap C-level exponentiation."""
    g = gcd(pow(2, _P_MINUS_1_EXP, n) - 1, n)
    if 1 < g < n:
        return g
    if g == n:
        # Both factors were smooth for base 2; another base often
        # has a smaller order modulo one of them.
        g = gcd(pow(3, _P_MINUS_1_EXP, n) - 1, n)
        if 1 < g < n:
            return g
    return None


def _brent(n, c):
    """One Brent Pollard-Rho search; proper factor or None."""
    y = 2
    r = 1
    q = 1
    g = 1
    ys = y
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            take = 128 if r - k > 128 else r - k
            for _ in range(take):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            k += take
        r <<= 1
        if r > (1 << 24):
            return None
    if g == n:
        while True:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
    return g if 1 < g < n else None


def _split_one(n):
    if n.bit_length() >= 50:
        d = _pollard_p_minus_1(n)
        if d is not None:
            return d
    c = 1
    while True:
        d = _brent(n, c)
        if d is not None:
            return d
        c += 1


def _split_chunk(ns):
    return [(n, _split_one(n)) for n in ns]


def _split_all(pending):
    """pending: dict composite -> owners.  Return {composite: factor}."""
    ns = list(pending)
    big = sum(1 for n in ns if n.bit_length() >= 44)
    workers = 1
    if len(ns) >= 24 and big >= 24:
        try:
            workers = len(os.sched_getaffinity(0))
        except (AttributeError, OSError):
            workers = os.cpu_count() or 1
    if workers > 1:
        try:
            import multiprocessing as mp

            workers = min(workers, len(ns))
            chunks = [ns[i::workers] for i in range(workers)]
            with mp.get_context("fork").Pool(workers) as pool:
                parts = pool.map(_split_chunk, chunks)
            return {n: d for part in parts for n, d in part}
        except Exception:
            pass  # fall through to the serial path
    return {n: _split_one(n) for n in ns}


# -------------------------------------------------------------- factoring

def factor_all(values):
    """Return {value: sorted prime factor list} for distinct values."""
    results = {v: [] for v in values}
    # Work items: (owner value, m) where m still needs factoring.
    # Composites that survive classification wait in `pending`,
    # keyed by m so duplicates are split only once.
    stack = [(v, v) for v in values]
    while stack or True:
        pending = {}
        while stack:
            owner, m = stack.pop()
            if m == 1:
                continue
            rest = _strip_small(m, results[owner])
            if rest == 1:
                continue
            if _is_prime(rest):
                results[owner].append(rest)
                continue
            root = isqrt(rest)
            if root * root == rest:
                stack.append((owner, root))
                stack.append((owner, root))
                continue
            done = False
            for k in (3, 5):
                root = _iroot(rest, k)
                if root > 1 and pow(root, k) == rest:
                    for _ in range(k):
                        stack.append((owner, root))
                    done = True
                    break
            if done:
                continue
            pending.setdefault(rest, []).append(owner)
        if not pending:
            break
        splits = _split_all(pending)
        for m, owners in pending.items():
            d = splits[m]
            e = m // d
            for owner in owners:
                stack.append((owner, d))
                stack.append((owner, e))
    for v in results:
        results[v].sort()
    return results


# -------------------------------------------------------------------- I/O

def main():
    data = None
    out_path = None
    try:
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        names.sort()
        name = names[0]
        with open(os.path.join("/input", name), "rb") as fh:
            data = fh.read()
        stem = name[:-3]
        try:
            os.makedirs("/output", exist_ok=True)
            out_path = os.path.join("/output", stem + ".out")
        except OSError:
            out_path = None
    if data is None:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    count = nums[0]
    values = nums[1:1 + count]
    factored = factor_all(list(dict.fromkeys(values)))
    text = "\n".join(" ".join(map(str, factored[v])) for v in values)
    if text:
        text += "\n"
    if out_path is not None:
        with open(out_path, "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
