# sigma(X) below 2^62: small trial division, exact Miller-Rabin,
# Pollard-Brent splitting with fresh constants on a closed cycle.
import os
from math import gcd, isqrt

SMALL = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
         53, 59, 61, 67, 71, 73, 79, 83, 89, 97]
BASES = SMALL[:12]  # first 12 primes: exact below 3.18e23


def is_prime(n):
    for p in SMALL:
        if n % p == 0:
            return n == p
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in BASES:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def split(n):
    # One nontrivial factor of composite n, Brent batching gcds.
    if n % 2 == 0:
        return 2
    root = isqrt(n)
    if root * root == n:
        return root
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    d = split(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    primes = []
    rest = x
    for p in SMALL:
        if rest == 1 or p * p > rest:
            break
        while rest % p == 0:
            primes.append(p)
            rest //= p
    if rest > 1:
        factor(rest, primes)
    primes.sort()
    total, i = 1, 0
    while i < len(primes):
        p, term = primes[i], 1
        while i < len(primes) and primes[i] == p:
            term = term * p + 1
            i += 1
        total *= term
    return total


input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
name = os.listdir(input_dir)[0]
with open(os.path.join(input_dir, name), "rb") as handle:
    values = list(map(int, handle.read().split()))[1:]
cache = {}
lines = []
for value in values:
    if value not in cache:
        cache[value] = sigma(value)
    lines.append(str(cache[value]))
output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
os.makedirs(output_dir, exist_ok=True)
out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
with open(os.path.join(output_dir, out_name), "w") as handle:
    handle.write("\n".join(lines) + "\n")
