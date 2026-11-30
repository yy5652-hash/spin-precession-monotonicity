from fractions import Fraction as Q
from math import comb, prod


def c(k):
    return Q(comb(2 * k, k), 4**k)


def folded_gram(n):
    size = (n + 1) // 2
    row = [c(3 * j) * c(3 * (n - j)) for j in range(size)]
    column = [
        (6 * b + 3) * (6 * (n - b) - 3) * c(3 * b + 1) * c(3 * (n - b) - 2)
        for b in range(n)
    ]
    kernel = [
        [Q(1, 6 * b + 3 - 6 * i) - Q(1, 6 * b + 3 - 6 * (n - i))
         for b in range(n)]
        for i in range(size)
    ]
    matrix = [[Q(0)] * size for _ in range(size)]
    for i in range(size):
        for j in range(i + 1):
            entry = sum(w * u * v for w, u, v in zip(column, kernel[i], kernel[j])) / 2
            matrix[i][j] = row[j] * entry
            matrix[j][i] = row[i] * entry
    return row, matrix


def gamma_step(a, n):
    return prod(1 + 1 / (6 * a + 2 * k - 1) for k in range(1, 3 * n + 1))


def residue_bracket(n, i, j, weight, terms=48):
    def exterior(a):
        left = 1 / (a + i) - 1 / (a + n - i)
        right = 1 / (a + j) - 1 / (a + n - j)
        return a * gamma_step(a, n) * left * right * weight

    subtotal = sum(exterior(k + Q(1, 3)) - exterior(k + Q(2, 3)) for k in range(terms))
    # For a >= terms, each pair is bounded via the derivative of exterior(a).
    tail = (
        (5 + Q(n, 2 * terms)) * gamma_step(Q(terms), n)
        * (n - 2 * i) * (n - 2 * j) * weight / (9 * (terms - 1)**3)
    )
    # Archimedes' bounds for pi and rational bounds checked by squaring for sqrt(3).
    root_lo, root_hi = Q(173205, 100000), Q(173206, 100000)
    assert root_lo**2 < 3 < root_hi**2
    assert subtotal > tail
    return ((subtotal - tail) * root_lo / (9 * Q(22, 7)),
            (subtotal + tail) * root_hi / (9 * Q(223, 71)))


def check_referee_recurrences():
    for k in range(41):
        s = 6 * k
        alpha = c(3 * k) / c(k)
        h = [(6 * t + 1) * c(3 * t) / c(t) for t in range(k, k + 3)]
        d = (s + 2) * (s + 4)
        assert (h[1] - h[0]) / alpha == 6 - Q(3 * (s + 7), d) > 0
        assert (h[2] - 2 * h[1] + h[0]) / alpha == Q(45 * (s + 1), d * (s + 8) * (s + 10)) > 0


def main():
    check_referee_recurrences()
    old = []
    count = 0
    for n in range(1, 62):
        weights, gram = folded_gram(n)
        assert all(entry > 0 for row in gram for entry in row)
        assert all(gram[i][j] > entry for i, row in enumerate(old) for j, entry in enumerate(row))
        if n <= 5:
            for i, row in enumerate(gram):
                for j, entry in enumerate(row):
                    lo, hi = residue_bracket(n, i, j, weights[j])
                    correction = entry - Q(i == j, 9)
                    assert lo < correction < hi
                    assert hi - lo < correction / 10
                    count += 1
        old = gram
    print('Exact folded entry increases for n=1,...,60. All folded entries are positive.')
    print(f'Exact rational residue-series enclosures for {count} entries at n=1,...,5.')
    print('Exact corrected referee difference identities for k=0,...,40.')


if __name__ == '__main__':
    main()
