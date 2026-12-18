"""Fast prime factorisation of up to 128 integers below 2^62.

Strategy, cheapest test first:
  * strip factors of two with the low-bit trick;
  * one gcd against the primorial of the odd primes up to 1000 finds every
    small prime factor at once (the gcd is computed in C and is far cheaper
    than trial-dividing by 167 primes in Python);
  * perfect squares and cubes are recognised directly, so prime powers
    never reach the rho search;
  * deterministic Miller-Rabin (base sets chosen by size, the seven-base
    set that is exact below 2^64 for the largest inputs);
  * Pollard's rho with Brent's cycle search and batched gcd for the rest.

Everything is deterministic: the rho polynomial sequence is fixed, so two
runs on the same input write identical bytes.
"""

import os
from math import cbrt, gcd, isqrt, prod


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(3, limit + 1, 2) if sieve[i]]


_SMALL_PRIMES = _primes_upto(1000)          # odd primes up to 1000
_PRIMORIAL = prod(_SMALL_PRIMES)            # their product, ~1380 bits
_CUBE_RESIDUES = frozenset((i * i * i) % 63 for i in range(63))


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64.

    Callers guarantee n is odd and free of prime factors up to 1000, so
    n <= 10**6 is certainly prime and no base below is a multiple of n
    in the size range where it is used.
    """
    if n <= 1_000_000:
        return n > 1
    if n < 2_152_302_898_747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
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
    """Return a nontrivial factor of the composite n (Brent's rho)."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            x = y
            # Advance r steps without comparing.  The inner loops are
            # unrolled eightfold: on 62-bit operands the interpreter, not
            # the arithmetic, is the bottleneck.
            left = r
            while left >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                left -= 8
            for _ in range(left):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                step = r - k
                if step > 128:
                    step = 128
                # Accumulate the difference product q, reducing it only
                # every eight steps: q stays under 2**560, and skipping
                # seven modular reductions in eight is measurably faster
                # than reducing after every step.
                left = step
                while left >= 8:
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
                    left -= 8
                for _ in range(left):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += step
            r <<= 1
        if g == n:
            # The batch caught both factors at once; replay it singly.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # unlucky polynomial; try the next one


def _factor_rest(n, out):
    """Append the prime factors of n; n has no prime factor <= 1000."""
    while n > 1:
        root = isqrt(n)
        if root * root == n:
            _factor_rest(root, out)
            _factor_rest(root, out)
            return
        if n % 63 in _CUBE_RESIDUES:
            r = round(cbrt(n))
            for cand in (r - 1, r, r + 1):
                if cand > 1 and cand * cand * cand == n:
                    _factor_rest(cand, out)
                    _factor_rest(cand, out)
                    _factor_rest(cand, out)
                    return
        if _is_prime(n):
            out.append(n)
            return
        d = _rho(n)
        _factor_rest(d, out)
        n //= d


def _factor(n):
    """Return the sorted list of prime factors of n."""
    out = []
    low = n & -n
    twos = low.bit_length() - 1
    if twos:
        out.extend([2] * twos)
        n >>= twos
    if n > 1:
        g = gcd(n, _PRIMORIAL)
        if g > 1:
            # g is the squarefree kernel of n's small factors; walk the
            # primes in order, dividing g down as factors are found, and
            # stop as soon as what remains of g must itself be prime.
            for p in _SMALL_PRIMES:
                if p * p > g:
                    break
                if g % p == 0:
                    while n % p == 0:
                        out.append(p)
                        n //= p
                    g //= p
                    if g == 1:
                        break
            if g > 1:
                while n % g == 0:
                    out.append(g)
                    n //= g
        if n > 1:
            _factor_rest(n, out)
    out.sort()
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
    with open(os.path.join(in_dir, name), "rb") as fh:
        values = list(map(int, fh.read().split()))
    count = values[0]
    cache = {}
    lines = []
    for x in values[1 : 1 + count]:
        line = cache.get(x)
        if line is None:
            line = " ".join(map(str, _factor(x)))
            cache[x] = line
        lines.append(line)
    out_name = name[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
