"""Exact integer enclosures for the half-integer branch of Eq. (35)."""

from argparse import ArgumentParser
from fractions import Fraction
from math import comb

from flint import fmpz_poly
import numpy as np
from scipy.fft import next_fast_len
from scipy.sparse.linalg import LinearOperator, eigsh


FIXED = 1 << 96
QUOTIENT = 10**14


def binomial_floors(last):
    lower = [FIXED]
    for m in range(1, last + 1):
        lower.append(lower[-1] * (2 * m - 1) // (2 * m))
    return lower


def propose(n, weights, previous):
    """Find a candidate only. The exact enclosure uses its integer conversion."""
    if not n:
        return np.ones(1), [1]

    d = np.sqrt(np.asarray(weights, dtype=np.float64) / float(FIXED))
    if n == 1:
        indices = np.arange(n + 1)
        dense = d[:, None] * d / (6 * (n - indices[:, None] - indices) + 3)
        vector = np.linalg.eigh(dense)[1][:, -1]
    else:
        length = next_fast_len(2 * n + 1, real=True)
        kernel = np.fft.rfft(1 / (6 * np.arange(-n, n + 1) + 3), n=length)

        def matvec(vector):
            convolution = np.fft.irfft(kernel * np.fft.rfft(d * vector, n=length), n=length)
            return d * convolution[n:2 * n + 1][::-1]

        middle = n // 2
        seed = np.insert(previous, middle, (previous[middle - 1] + previous[middle]) / 2)
        operator = LinearOperator((n + 1, n + 1), matvec=matvec, dtype=np.float64)
        vector = eigsh(operator, k=1, which="LA", v0=seed, tol=0)[1][:, 0]

    vector = abs(vector)
    weighted = vector / d
    candidate = [max(1, round(x * (1 << 50))) for x in weighted / max(weighted)]
    return vector, candidate


def enclose(n, c, kernel, previous):
    weights = [
        (6 * (n - i) + 3) * c[3 * i] * c[3 * (n - i) + 1] // FIXED
        for i in range(n + 1)
    ]
    vector, candidate = propose(n, weights, previous)
    kernel_poly = fmpz_poly(kernel)
    weighted_poly = fmpz_poly([v * x for v, x in zip(weights, candidate)])
    convolution = (kernel_poly * weighted_poly).coeffs()
    max_weight = 6 * n + 3
    # Uniform numerator error for a matrix entry, in units of 1/FIXED**2.
    entry_error = FIXED * (1 + max_weight * (3 * n + 2))
    radius = entry_error * sum(candidate)
    lower, upper = QUOTIENT, 0
    for i, x in enumerate(candidate):
        numerator = int(convolution[2 * n - i])
        denominator = FIXED**2 * x
        lower = min(lower, ((numerator - radius) * QUOTIENT) // denominator)
        upper = max(upper, -((-(numerator + radius) * QUOTIENT) // denominator))

    if n <= 24:
        cross_check(n, candidate, convolution, weights, kernel, lower, upper)
    assert 0 < lower <= upper < QUOTIENT, (n, lower, upper)
    return lower, upper, vector


def cross_check(n, candidate, convolution, weights, kernel, lower, upper):
    exact_weights = [
        Fraction((6 * (n - i) + 3) * comb(6 * i, 3 * i)
                 * comb(6 * (n - i) + 2, 3 * (n - i) + 1), 4**(3*n + 1))
        for i in range(n + 1)
    ]
    for i, x in enumerate(candidate):
        index = 2 * n - i
        assert sum(kernel[index - j] * w * y for j, (w, y) in
                   enumerate(zip(weights, candidate))) == convolution[index]
        ratio = sum(w * y / (6 * (n - i - j) + 3)
                    for j, (w, y) in enumerate(zip(exact_weights, candidate))) / x
        assert lower <= QUOTIENT * ratio <= upper


def check_certificate(last):
    c = binomial_floors(3 * last + 1)
    kernel = [FIXED // (6 * d + 3) for d in range(-last, last + 1)]
    previous = old_lower = minimum = argmin = None
    max_width = 0
    for n in range(last + 1):
        lower, upper, previous = enclose(n, c, kernel[last - n:last + n + 1], previous)
        max_width = max(max_width, upper - lower)
        if n:
            gap = old_lower - upper
            assert gap > 0, (n - 1, old_lower, upper)
            if minimum is None or gap < minimum:
                minimum, argmin = gap, n - 1
        else:
            assert lower <= QUOTIENT // 2 <= upper
        old_lower = lower
        if n and n % 1024 == 0:
            print(f"Certified through index {n}.", flush=True)

    print(f"Exact strict score order for all {last} adjacent pairs starting at 0 <= n < {last}.")
    print(f"Minimum certified score gap: {minimum}/{2 * QUOTIENT} at n={argmin}.")
    print(f"Maximum score enclosure width: {max_width}/{2 * QUOTIENT}.")
    print("Direct integer convolution and exact rational component ratios agree through n=24."
          if last >= 24 else f"Direct integer and rational checks agree through n={last}.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--last", type=int, default=128)
    args = parser.parse_args()
    if args.last < 1:
        parser.error("--last must be positive")
    check_certificate(args.last)
