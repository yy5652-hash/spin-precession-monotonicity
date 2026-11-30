"""Exact rational checks for the constants and selected profile convolutions."""

from fractions import Fraction as F
from math import isqrt


SCALE = 2**192
FIRST = 10_000


def check_constants():
    pi_lower, pi_upper = F(25, 8), F(22, 7)
    assert F(7, 4)**2 < pi_lower < pi_upper < F(9, 5)**2
    assert F(3, 4)**2 * pi_upper < F(27, 20)**2
    assert F(1, 100)**2 < F(3, 27**2) / pi_upper**3
    assert F(3, 27**2) / pi_lower**3 < F(1, 80)**2
    assert F(1, 10)**2 < F(1, 27) / pi_upper < F(1, 27) / pi_lower < F(1, 9)**2
    assert 3 * pi_upper < F(7, 2)**2

    n = FIRST
    root = isqrt(n)
    assert root**2 == n
    assert F(2, 3) * (1 + F(1, n)) < F(9, 10)**2
    assert 2 + F(9, 10) * root <= root
    assert F(31, 10) + 3 * F(7, 4) < F(17, 2)
    assert F(17, 2) + (F(17, 2) + 4 * root) / n + F(12, root) < 9
    assert F(22, root) + F(10, n) < F(1, 4)
    assert F(1, 160) * F(101, 100 * 80) < F(1, 100)**2
    assert max(F(18, 160), F(101 * 9, 100 * 80)) + F(1, 400) < F(5, 36)
    assert F(1, 9) + F(1, n) < F(5, 6) * F(1, 6)
    assert F(65, 576) * 9 * F(100, 101) > 1
    assert F(5, 18) * F(5, 3) * 10 < 5
    assert 1 - F(2, root) > F(3, 4)

    assert (F(4, 3) + F(2, 3 * root))**2 / 3 < 1
    assert F(3, 4) * (1 - F(6, n))**2 > F(4, 5)**2
    assert F(8, 3)**2 / 3 < 4
    assert F(27, 20) * F(15, 8)**2 < 5
    assert 3 * F(7, 3)**2 < F(41, 10)**2
    derivative = F(3, 2) * F(7, 3) + F(11, 6) * F(23, 20) + F(2, 3) * F(4, 3)
    assert 3 * derivative**2 < 12**2
    assert 3 * F(23, 20)**2 < 4
    assert 2**5 < 6**2 and 2**7 < 12**2
    assert 3 * (1 + F(8, 5 * n)) < 4
    assert 2 + F(16, 5 * n) < F(3, 2)**2
    assert 2 * (F(41, 10) * 6 / 2 + 12 * 12) < 314
    assert F(3, 2) * F(41, 10) * 6 < 37
    assert 2 * F(3, 20) * 2 * 8 < 5
    assert F(21, 4) + F(181, 5) + F(314 + 37 + 5, root) < 46

    assert F(1, 6) * (1 + F(1, 6 * n)) + F(1, 9) + F(1, n) + F(1, 6) < F(1, 2)
    assert F(5, 36) * F(5, 6) * 200 * F(100, 99)**2 < 24
    assert F(5, 36) * F(1, 2) * 100 * F(5, 4)**2 < 11
    assert 1 + 24 <= 30 and 46 + 11 <= 65
    assert 75 + F(130, 3) + 2 - F(7, 5) * root == -F(59, 3)
    print("Exact rational threshold and sign constants verified.")


def ceiling(numerator, denominator):
    return -(-numerator // denominator)


def enclose(value):
    scaled = value * SCALE
    return scaled.numerator // scaled.denominator, ceiling(scaled.numerator, scaled.denominator)


def multiply(first, second):
    assert first[0] >= 0 and second[0] >= 0
    return first[0] * second[0] // SCALE, ceiling(first[1] * second[1], SCALE)


def divide(first, second):
    assert first[0] >= 0 and second[0] > 0
    return first[0] * SCALE // second[1], ceiling(first[1] * SCALE, second[0])


def arctan_bounds(reciprocal):
    partial = sum((F((-1)**k, (2*k + 1) * reciprocal**(2*k + 1)) for k in range(60)), F(0))
    return partial, partial + F(1, 121 * reciprocal**121)


def sqrt_pi_bounds():
    low_five, high_five = arctan_bounds(5)
    low_other, high_other = arctan_bounds(239)
    lower = enclose(16 * low_five - 4 * high_other)[0]
    upper = enclose(16 * high_five - 4 * low_other)[1]
    return isqrt(lower * SCALE), isqrt(upper * SCALE) + 1


def binomial_bounds(last):
    result = [(SCALE, SCALE)]
    for m in range(1, last + 1):
        lower, upper = result[-1]
        result.append(((2*m - 1) * lower // (2*m), ceiling((2*m - 1) * upper, 2*m)))
    return result


def make_profile(last, shift, strength, rate, left):
    def transform(index):
        x = index + shift
        return (1 + strength) / x - strength / (x + rate)

    normalizer = transform(0) if left else 1
    return [enclose(transform(k) / normalizer) for k in range(last + 1)]


def convolutions(n, a, g, left, right):
    lower = [0] * 4
    upper = [0] * 4
    for i in range(n + 1):
        k = n - i
        weight = multiply(a[i], g[k])
        left_0, left_1 = left[0][i], left[1][i]
        right_0, right_1 = right[0][k], right[1][k]
        terms = (
            divide(multiply(weight, multiply(left_0, left_1)), g[n]),
            multiply(weight, multiply(left_0, right_1)),
            multiply(weight, multiply(left_1, right_0)),
            multiply(multiply(weight, g[n]), multiply(right_0, right_1)),
        )
        for block, (lo, hi) in enumerate(terms):
            lower[block] += lo
            upper[block] += hi
    return tuple(zip(lower, upper))


def check_profiles():
    indices = (FIRST, FIRST + 1, 16_384)
    last = max(indices) + 1
    c = binomial_bounds(3*last + 1)
    sqrt_pi = sqrt_pi_bounds()
    a = [multiply(sqrt_pi, c[3*i]) for i in range(last + 1)]
    g = [multiply(multiply(sqrt_pi, c[3*i + 1]), enclose(3*i + F(3, 2))) for i in range(last + 1)]
    left = (
        make_profile(last, F(1, 3), F(1, 2), F(3, 2), True),
        make_profile(last, F(1, 3), F(2), F(4, 9), True),
    )
    right = (
        make_profile(last, F(2, 3), F(1, 3), F(1, 2), False),
        make_profile(last, F(2, 3), F(2, 3), F(1, 4), False),
    )
    for n in indices:
        current = convolutions(n, a, g, left, right)
        following = convolutions(n + 1, a, g, left, right)
        bounds = [F(next_hi - lo, SCALE) for (lo, _), (_, next_hi) in zip(current, following)]
        assert bounds[0] < F(1, n*n)
        assert bounds[3] < F(46, n*n)
        for bound in bounds[1:3]:
            difference = F(2, n*n) - bound
            assert difference > 0 and difference**2 > F(49, 25*n**3)
        print(f"Four outward interval convolution bounds passed at n={n}.")


if __name__ == "__main__":
    check_constants()
    check_profiles()
