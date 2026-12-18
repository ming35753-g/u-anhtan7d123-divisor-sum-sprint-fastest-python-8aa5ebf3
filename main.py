"""Divisor Sum Sprint: exact sigma(X) for up to 128 integers below 2^62.

Strategy, tuned for the hidden mix (primes, smooth numbers, prime powers,
squares, pseudoprimes, and a few hard semiprimes per test):

* strip prime factors up to 997 with C-speed gcds against primorial
  chunks, trial-dividing only the chunk that actually shares a factor;
* decide primality with deterministic Miller-Rabin base sets chosen by
  size (small prime bases below their proven strong-pseudoprime bounds,
  the seven Sinclair bases that decide every integer below 2^64 above);
* split composites with a perfect-square / perfect-cube check first
  (squares of 31-bit primes would otherwise cost a full Pollard run),
  a short Fermat scan for close prime pairs, then Brent's Pollard rho
  with batched gcds and a deterministic retry sequence;
* sigma from the factorisation as prod((p**(e+1) - 1) // (p - 1)),
  in exact Python integers, with a cache for repeated inputs.
"""

import os
from math import gcd, isqrt

# Primorial chunks: product of the primes in each tuple, kept below 2^62
# so gcd(n, chunk) stays in fast small-limb arithmetic.
_CHUNKS = (
    (614889782588491410,
     (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)),
    (3749562977351496827,
     (53, 59, 61, 67, 71, 73, 79, 83, 89, 97)),
    (4343678784233766587,
     (101, 103, 107, 109, 113, 127, 131, 137, 139)),
    (538945254996352681,
     (149, 151, 157, 163, 167, 173, 179, 181)),
    (3534749459194562711,
     (191, 193, 197, 199, 211, 223, 227, 229)),
    (61247129307885343,
     (233, 239, 241, 251, 257, 263, 269)),
    (166996819598798201,
     (271, 277, 281, 283, 293, 307, 311)),
    (473141564456317433,
     (313, 317, 331, 337, 347, 349, 353)),
    (1101659633899205489,
     (359, 367, 373, 379, 383, 389, 397)),
    (2370246348458581727,
     (401, 409, 419, 421, 431, 433, 439)),
    (4340108409515894501,
     (443, 449, 457, 461, 463, 467, 479)),
    (15916020492768661,
     (487, 491, 499, 503, 509, 521)),
    (27616086651273059,
     (523, 541, 547, 557, 563, 569)),
    (41286304414422503,
     (571, 577, 587, 593, 599, 601)),
    (57479418703449703,
     (607, 613, 617, 619, 631, 641)),
    (79639838960691551,
     (643, 647, 653, 659, 661, 673)),
    (114177508858406251,
     (677, 683, 691, 701, 709, 719)),
    (166344120115920749,
     (727, 733, 739, 743, 751, 757)),
    (229547234998513507,
     (761, 769, 773, 787, 797, 809)),
    (315199737746363081,
     (811, 821, 823, 827, 829, 839)),
    (418706125428900509,
     (853, 857, 859, 863, 877, 881)),
    (552511361260261967,
     (883, 887, 907, 911, 919, 929)),
    (747167199075879979,
     (937, 941, 947, 953, 967, 971)),
    (948892238557,
     (977, 983, 991, 997)),
)

# Deterministic Miller-Rabin bases by size.  The small sets are the
# proven bounds for the first prime bases (and {2, 7, 61} below
# 4,759,123,141); the last set decides every n < 2^64.
_MR_SMALL = (2, 3)
_MR_25M = (2, 3, 5)
_MR_4B = (2, 7, 61)
_MR_2T = (2, 3, 5, 7, 11)
_MR_3T = (2, 3, 5, 7, 11, 13)
_MR_341T = (2, 3, 5, 7, 11, 13, 17)
_MR_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Deterministic primality for odd n with no prime factor <= 997."""
    if n < 1373653:
        bases = _MR_SMALL
    elif n < 25326001:
        bases = _MR_25M
    elif n < 4759123141:
        bases = _MR_4B
    elif n < 2152302898747:
        bases = _MR_2T
    elif n < 3474749660383:
        bases = _MR_3T
    elif n < 341550071728321:
        bases = _MR_341T
    else:
        bases = _MR_64
    d = n - 1
    s = (d & -d).bit_length() - 1  # exponent of 2 in n - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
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


def _pollard(n):
    """Return a nontrivial factor of composite n (Brent's rho).

    The polynomial starts at x^2 + 7 from 2 rather than x^2 + 1, and a
    failed cycle retries with the next constant, so numbers crafted to
    defeat one fixed polynomial still split.  Fully deterministic.
    """
    c = 7
    while True:
        y = 2
        r = 1
        g = 1
        x = ys = 2
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                for _ in range(64 if r - k > 64 else r - k):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 64
            r <<= 1
        if g == n:
            # Backtrack through the last block one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1
        if c in (0,):
            c += 1


def _factor_into(n, factors):
    """Add the prime factorisation of n > 1 into dict `factors`."""
    # Strip small primes via primorial gcds.
    for chunk, primes in _CHUNKS:
        if primes[0] * primes[0] > n:
            break  # every prime up to sqrt(n) already ruled out: prime
        if gcd(n, chunk) != 1:
            for p in primes:
                if n % p == 0:
                    e = 0
                    while n % p == 0:
                        n //= p
                        e += 1
                    factors[p] = factors.get(p, 0) + e
                    if n == 1:
                        return
    if n == 1:
        return
    if n < 1018081:  # 1009^2: no factor <= 997 left, so n is prime
        factors[n] = factors.get(n, 0) + 1
        return
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if _is_prime(m):
            factors[m] = factors.get(m, 0) + 1
            continue
        # Perfect square: factor the root once, double its exponents.
        root = isqrt(m)
        if root * root == m:
            sub = {}
            _factor_into(root, sub)
            for p, e in sub.items():
                factors[p] = factors.get(p, 0) + 2 * e
            continue
        # Perfect cube (prime cubes are common in the mix).
        croot = round(m ** (1.0 / 3.0))
        for cand in (croot - 2, croot - 1, croot, croot + 1, croot + 2):
            if cand > 1 and cand * cand * cand == m:
                sub = {}
                _factor_into(cand, sub)
                for p, e in sub.items():
                    factors[p] = factors.get(p, 0) + 3 * e
                break
        else:
            # Short Fermat scan: catches products of two close primes
            # for a few isqrts instead of a full Pollard run.
            a = root + 1
            found = 0
            for _ in range(24):
                b2 = a * a - m
                b = isqrt(b2)
                if b * b == b2 and a > b:
                    found = a - b
                    break
                a += 1
            if found > 1:
                stack.append(found)
                stack.append(m // found)
            else:
                d = _pollard(m)
                stack.append(d)
                stack.append(m // d)


def sigma(n, cache):
    """Sum of all positive divisors of n, exact."""
    got = cache.get(n)
    if got is not None:
        return got
    factors = {}
    _factor_into(n, factors)
    total = 1
    for p, e in factors.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    cache[n] = total
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    cache = {}
    lines = [str(sigma(int(tok), cache)) for tok in data[1:1 + count]]
    out_name = name[:-3] + ".out"
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
