import os
from math import gcd, isqrt, prod
from itertools import compress

# Primes up to 1000 and their product (primorial).  One gcd against the
# primorial finds every prime factor <= 1000 of a number at once, in C,
# instead of a Python trial-division loop over 168 primes.
_B = 1000
_sieve = bytearray(b"\x01") * (_B + 1)
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i:_B + 1:_i] = b"\x00" * ((_B - _i * _i) // _i + 1)
PRIMES = list(compress(range(_B + 1), _sieve))
PRIMORIAL = prod(PRIMES)
del _sieve, _i, _B

# Deterministic Miller-Rabin base sets.  Sinclair's seven bases decide
# every integer below 2^64 (the inputs here are below 2^62); the smaller
# sets are the proven ones for their bounds (Jaeschke) and save powmods
# on the many smaller remainders and subfactors.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_BASES_32 = (2, 7, 61)                    # n < 4759123141
_BASES_40 = (2, 13, 23, 1662803)          # n < 1122004669633
_BASES_41 = (2, 3, 5, 7, 11)              # n < 2152302898747


def is_prime(n):
    """Deterministic primality for n < 2^64; n has no factor <= 1000."""
    if n < 2:
        return False
    if n < 4759123141:
        bases = _BASES_32
    elif n < 1122004669633:
        bases = _BASES_40
    elif n < 2152302898747:
        bases = _BASES_41
    else:
        bases = _BASES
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


def strip_small(x):
    """Remove prime factors <= 1000.  Return (factors, remaining)."""
    g = gcd(x, PRIMORIAL)
    if g == 1:
        return [], x
    factors = []
    # Factor g (squarefree, all prime factors <= 1000) by trial division;
    # the loop only runs while p*p <= g, so it is short in practice.
    rest = g
    for p in PRIMES:
        if p * p > rest:
            break
        if rest % p == 0:
            while x % p == 0:
                factors.append(p)
                x //= p
            while rest % p == 0:
                rest //= p
            if rest == 1:
                return factors, x
    if rest > 1:
        # rest is prime (a single prime factor of x, <= 1000).
        while x % rest == 0:
            factors.append(rest)
            x //= rest
    return factors, x


def brent_one(n, c=1, y=2):
    """Pollard-Brent for a single composite n; return a nontrivial factor."""
    g = 1
    r = 1
    q = 1
    x = y
    ys = y
    while g == 1:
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
        if r > 1 << 24:
            return None
    if g == n:
        while True:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
    if g == n:
        return None
    return g


def brent_batch(ns):
    """Pollard-Brent for several composites at once.

    The walks for every n in ns are packed into one residue Y modulo
    M = prod(ns): since each n divides M, Y mod n is exactly the walk
    modulo n, and the same holds for the batched difference product Q.
    One big-int step in C therefore advances every walk together.
    Returns a list with one nontrivial factor per n (or None).
    """
    result = [None] * len(ns)
    pending = list(range(len(ns)))
    mod = prod(ns)
    y = 2
    c = 1
    r = 1
    while pending:
        x = y
        for _ in range(r):
            y = (y * y + c) % mod
        k = 0
        while k < r and pending:
            ys = y
            q = 1
            lim = r - k
            if lim > 64:
                lim = 64
            for _ in range(lim):
                y = (y * y + c) % mod
                q = q * (x - y) % mod
            k += 64
            if gcd(q, mod) == 1:
                continue
            still = []
            for idx in pending:
                n = ns[idx]
                g = gcd(q, n)
                if g == 1:
                    still.append(idx)
                elif g < n:
                    result[idx] = g
                else:
                    # Both factors divide the batch product: backtrack
                    # this walk alone from the segment start.
                    xi = x % n
                    yi = ys % n
                    found = None
                    for _ in range(lim + 2):
                        yi = (yi * yi + c) % n
                        g = gcd(xi - yi, n)
                        if 1 < g < n:
                            found = g
                            break
                        if g == n:
                            break
                    result[idx] = found
            if len(still) != len(pending):
                pending = still
                if not pending:
                    break
                # Shrink the packed modulus to the unfinished walks.
                mod = prod(ns[idx] for idx in pending)
                y %= mod
                x %= mod
        r <<= 1
        if r > 1 << 24:
            break
    return result


def factor_all(values):
    """Factor every distinct value; return {value: sorted prime factors}."""
    answers = {}
    stack = []
    for value in values:
        factors, rest = strip_small(value)
        answers[value] = factors
        if rest > 1:
            stack.append((value, rest))
    while stack:
        # Classify every pending part first, so all rho walks of this
        # round can be packed together below.
        rho = []
        while stack:
            value, n = stack.pop()
            root = isqrt(n)
            if root * root == n:
                stack.append((value, root))
                stack.append((value, root))
                continue
            # A prime cube would otherwise cost a rho walk of about
            # p**0.5 steps.  The float root is only a hint; the cube
            # equality check is exact.
            hint = round(n ** (1.0 / 3.0))
            if hint > 1 and hint * hint * hint == n:
                stack.append((value, hint))
                stack.append((value, hint))
                stack.append((value, hint))
                continue
            if is_prime(n):
                answers[value].append(n)
            else:
                rho.append((value, n))
        if not rho:
            break
        # Largest first, grouped by a packed-modulus bit budget: big-int
        # division is quadratic, so about 260 packed bits per group is
        # the measured sweet spot (four 62-bit walks, more smaller ones).
        rho.sort(key=lambda item: item[1], reverse=True)
        groups = []
        group = []
        bits = 0
        for item in rho:
            width = item[1].bit_length()
            if group and bits + width > 260:
                groups.append(group)
                group = []
                bits = 0
            group.append(item)
            bits += width
        if group:
            groups.append(group)
        for group in groups:
            if len(group) == 1:
                found = [brent_one(group[0][1])]
            else:
                found = brent_batch([n for _, n in group])
            for (value, n), d in zip(group, found):
                if d is None or d <= 1 or d >= n or n % d:
                    # Deterministic retry with a different polynomial.
                    d = None
                    for c in (2, 3, 5, 7, 11, 13):
                        d = brent_one(n, c=c, y=c + 1)
                        if d is not None:
                            break
                stack.append((value, d))
                stack.append((value, n // d))
    for factors in answers.values():
        factors.sort()
    return answers


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "rb") as handle:
            data = handle.read().split()
        if not data:
            continue
        count = int(data[0])
        values = [int(token) for token in data[1:1 + count]]
        answers = factor_all(dict.fromkeys(values))
        lines = [" ".join(map(str, answers[value])) for value in values]
        out_name = name[:-3] + ".out"
        with open(os.path.join(out_dir, out_name), "w") as handle:
            handle.write("\n".join(lines))
            handle.write("\n")


if __name__ == "__main__":
    main()
