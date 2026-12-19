"""Divisor Sum Sprint: exact sigma(x) for up to 128 integers below 2^62.

Strategy, in order of how much work each stage saves:

1. Strip every prime factor below 1000 with a single gcd against the
   primorial (the product of those primes) instead of 168 trial
   divisions.  The gcd says exactly which small primes occur; each is
   then divided out with its full exponent.
2. A leftover below 1000^2 with no factor below 1000 is necessarily
   prime, so it skips the square test and Miller-Rabin entirely.
   A perfect square is reduced to its root (exponents double) with
   math.isqrt, and a perfect cube to its cube root (exponents triple).
   This turns squares/cubes of large primes -- the most expensive
   inputs for Pollard's rho -- into a primality test on the root.
3. Primality is decided deterministically for 64-bit integers:
   bases (2, 7, 61) below 4,759,123,141, the first five primes below
   2,152,302,898,747, and the seven bases
   (2, 325, 9375, 28178, 450775, 9780504, 1795265022) above that,
   which are known to decide every integer below 2^64.  Strong
   pseudoprimes to small base sets are therefore still factored.
4. Remaining composites are split with Pollard's rho in Brent's form,
   batching 128 steps per gcd.  If a batch gcd comes back as n itself
   the batch is replayed step by step, and if that still gives n the
   polynomial constant changes and the search restarts, so inputs on
   which one polynomial cycles without revealing a factor are handled.

sigma is multiplicative: for x = prod p^e, sigma(x) is the product of
(p^(e+1) - 1) / (p - 1), computed in exact integer arithmetic, so
answers above 2^64 are exact.  Duplicate inputs are answered from a
cache.  The program is deterministic: same input, same output bytes.
"""

import os
from math import gcd, isqrt, prod

# Every prime below 1000.
PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997)
ODD_PRIMES = PRIMES[1:]
PRIMORIAL = prod(PRIMES)
# Deterministic Miller-Rabin bases for every integer below 2^64.
BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic primality for odd n > 1000 with no factor < 1000."""
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = BASES_64
    # Write n - 1 = d * 2^s with d odd.
    s = ((n - 1) & -(n - 1)).bit_length() - 1
    d = (n - 1) >> s
    for a in bases:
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


def pollard(n):
    """Return a nontrivial factor of the composite n (Brent's rho)."""
    gcd_local = gcd
    c = 3
    while True:
        y = 2
        q = 1
        g = 1
        r = 1
        x = y
        ys = y
        while g == 1 and r <= 1 << 22:
            x = y
            steps = r
            while steps:
                y = (y * y + c) % n
                steps -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                cnt = 128 if r - k > 128 else r - k
                while cnt:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    cnt -= 1
                g = gcd_local(q, n)
                k += 128
            r <<= 1
        if g == n:
            # The factor(s) hide inside the last batch: replay it.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd_local(x - ys, n)
        if 1 < g < n:
            return g
        # This polynomial cycled without revealing a factor; try another.
        c += 2


def sigma(x):
    """Sum of all positive divisors of x, exactly."""
    result = 1
    if not x & 1:
        e = (x & -x).bit_length() - 1
        x >>= e
        result = (1 << (e + 1)) - 1
        if x == 1:
            return result
    # One gcd against the primorial names every small prime factor.
    g = gcd(x, PRIMORIAL)
    while g > 1:
        for p in ODD_PRIMES:
            if p * p > g:
                p = g  # what is left of g is itself prime
            elif g % p:
                continue
            # Divide p out of x completely, accumulating 1 + p + ... + p^e.
            term = 1
            pp = 1
            while x % p == 0:
                x //= p
                pp *= p
                term += pp
            result *= term
            if p == g:
                g = 1
                break
            g //= p
            if g == 1:
                break
    if x == 1:
        return result
    # Factor what is left.  Every divisor of x is coprime to the primes
    # below 1000, so no small-factor work is needed below this point.
    # Stack items are (m, mult): m's prime exponents count mult times,
    # which is how squares (mult * 2) and cubes (mult * 3) are folded in.
    factors = {}
    stack = [(x, 1)]
    while stack:
        m, mult = stack.pop()
        if m == 1:
            continue
        if m < 1000000:
            # No divisor of m is below 1000 (small factors were stripped
            # above, and every stack item divides that stripped x), so a
            # composite m would need a factor <= sqrt(m) < 1000.  Hence
            # m is prime: skip the square test and Miller-Rabin.
            factors[m] = factors.get(m, 0) + mult
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append((r, mult * 2))
            continue
        if is_prime(m):
            factors[m] = factors.get(m, 0) + mult
            continue
        r = round(m ** (1 / 3))
        while (r + 1) ** 3 <= m:
            r += 1
        while r ** 3 > m:
            r -= 1
        if r * r * r == m:
            stack.append((r, mult * 3))
            continue
        d = pollard(m)
        stack.append((d, mult))
        stack.append((m // d, mult))
    for p, e in factors.items():
        result *= p + 1 if e == 1 else (pow(p, e + 1) - 1) // (p - 1)
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    cache = {}
    out = []
    for token in data[1:1 + int(data[0])]:
        x = int(token)
        ans = cache.get(x)
        if ans is None:
            ans = sigma(x)
            cache[x] = ans
        out.append(str(ans))
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
