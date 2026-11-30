"""Independent ball-arithmetic replay of the half-integer finite prefix.

For every 0 <= n <= 10000 this script reads the positive integer witness x
produced by codex_spin_prefix_certificate.py, and, using Arb ball arithmetic
(python-flint), encloses every component ratio (U_n x)_i / x_i, where
    U_n(i, j) = V_j / (6(n - i - j) + 3),
    V_j = (6(n - j) + 3) c_{3j} c_{3(n - j) + 1},   c_m = binom(2m, m) / 4^m.
By the weighted-average lemma (Lemma 3 of the paper) sigma_n lies between the
smallest lower endpoint and the largest upper endpoint. The script then checks
    lower(sigma_n) > upper(sigma_{n+1})   for 0 <= n < 10000,
i.e. p(3n + 3/2) > p(3n + 9/2). The arithmetic (rigorous balls) is independent
of the fixed-point integer error analysis used by the original certificate;
only the trial vectors are shared.
"""

import gzip
import json
import os
import struct
import sys
from fractions import Fraction
from pathlib import Path

from flint import arb, arb_poly, ctx

ctx.prec = 192
LAST = 10000
SHARDS = ((0, 3333), (3334, 6666), (6667, 10000))
DATA = Path(os.environ.get("SPIN_PREFIX_DIR",
                           Path(__file__).resolve().parent.parent / "outputs" / "prefix"))


def witnesses():
    for first, last in SHARDS:
        path = DATA / f"prefix_{first:05d}_{last:05d}.u64le.gz"
        with gzip.open(path, "rb") as stream:
            for n in range(first, last + 1):
                raw = stream.read(8 * (n + 1))
                assert len(raw) == 8 * (n + 1), (path, n)
                yield n, struct.unpack(f"<{n + 1}Q", raw)
            assert stream.read(1) == b"", path


def main():
    c = [arb(1)]
    for m in range(1, 3 * LAST + 2):
        c.append(c[-1] * (2 * m - 1) / (2 * m))
    kernel = [arb(1) / (6 * d + 3) for d in range(-LAST, LAST + 1)]
    previous_lower = None
    min_gap = None
    max_rel_radius = 0.0
    sample = {}
    for n, x in witnesses():
        assert min(x) > 0
        weights = [(6 * (n - j) + 3) * c[3 * j] * c[3 * (n - j) + 1] for j in range(n + 1)]
        k_poly = arb_poly(kernel[LAST - n: LAST + n + 1])
        w_poly = arb_poly([w * xj for w, xj in zip(weights, x)])
        prod = k_poly * w_poly
        lo = hi = None
        for i, xi in enumerate(x):
            ratio = prod[2 * n - i] / xi
            l = ratio.lower()
            u = ratio.upper()
            lo = l if lo is None or l < lo else lo
            hi = u if hi is None or u > hi else hi
        # sigma_n in [lo, hi]; compare with the previous index.
        if previous_lower is not None:
            gap = previous_lower - hi  # lower bound for sigma_{n-1} - sigma_n
            assert gap > 0, (n - 1, previous_lower, hi)
            score_gap = gap / 2  # p = (1 + sigma)/2
            if min_gap is None or score_gap < min_gap[0]:
                min_gap = (score_gap, n - 1)
        else:
            assert n == 0 and lo <= arb(1) / 2 <= hi
        previous_lower = lo
        if n in (0, 1, 2, 10, 100, 1000, 9999, 10000):
            sample[n] = [lo.str(20, radius=False), hi.str(20, radius=False)]
        if n % 2000 == 0:
            print(f"replayed through n={n}", flush=True)
    out = {
        "pairs_checked": LAST,
        "minimum_score_gap_lower_bound": min_gap[0].str(12, radius=False),
        "minimum_score_gap_index": min_gap[1],
        "sigma_brackets_sample": sample,
        "precision_bits": ctx.prec,
    }
    print(json.dumps(out, indent=2))
    # Cross-check against the integer certificate's minimum score gap.
    result = json.loads((DATA / "prefix_result.json").read_text())
    integer_gap = Fraction(result["minimum_score_gap_numerator"], result["score_denominator"])
    assert min_gap[0] >= arb(integer_gap.numerator) / integer_gap.denominator
    print("Ball-arithmetic minimum gap is at least the integer-certificate minimum gap.")
    print(f"All {LAST} adjacent half-integer comparisons 0 <= n < {LAST} verified.")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("assertions must be enabled")
    main()
