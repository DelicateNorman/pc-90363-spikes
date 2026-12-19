"""Multilinear check from the actual jump, conormal and pressure.
The three incident tags are square-zero, not Fourier mode numbers.
Horizontal first derivatives here omit i. No assumed cubic formula.
"""

from mpmath import mp
from math import factorial


def add(*parts):
    return [sum(row) for row in zip(*parts)]


def scale(a, x):
    return [a * z for z in x]


def mul(x, y):
    p = [mp.mpf(0)] * 8
    for i, X in enumerate(x):
        if X:
            for j, Y in enumerate(y):
                if not i & j:
                    p[i + j] += X * Y
    return p


def check(vec, omit=False):
    mu = mp.mpf(2)
    Q = mp.asinh(1)
    M = 2 * Q / (mp.tanh(Q) + Q / mp.cosh(Q) ** 2)
    G = M * Q * mp.tanh(Q) - Q**2
    k = [
        [
            sum([vec[j][axis] for j in range(3) if mask >> j & 1], mp.mpf(0))
            for axis in range(2)
        ]
        for mask in range(8)
    ]
    r = [mp.hypot(*w) for w in k]
    T = [x * mp.tanh(x) for x in r]

    def dx(u, i):
        return [a * b[i] for a, b in zip(u, k)]

    def zz(A, side, n):
        return [
            a * x ** (2 * (n // 2)) * (side * t if n % 2 else 1)
            for a, x, t in zip(A, r, T)
        ]

    def dot(x, y):
        return add(*(mul(a, b) for a, b in zip(x, y)))

    one = [mp.mpf(1)] + [mp.mpf(0)] * 7
    u = [mp.mpf(int(i in (1, 2, 4))) for i in range(8)]

    def run():
        ab = [[mp.mpf(0)] * 8 for _ in range(2)]
        grad = [dx(u, i) for i in range(2)]

        def evaluate(A, side):
            def shift(P, n):
                return add(
                    *(
                        scale(mp.mpf(1) / factorial(j), mul(power, zz(P, side, n + j)))
                        for j, power in enumerate([one, u, mul(u, u)])
                    )
                )

            h = [shift(dx(A, i), 0) for i in range(2)]
            z = shift(A, 1)
            return (
                shift(A, 0),
                add(z, dot(grad, h)),
                z,
                add(mul(z, z), scale(-1, dot(h, h))),
            )

        def boundary():
            tr, j, z, a = evaluate(ab[0], 1)
            tp, b, w, g = evaluate(ab[1], -1)
            j = scale(mu, j)
            pressure = scale(
                M * (mu + 1) / mu,
                add(
                    scale(mu / 2, a),
                    scale(-mp.mpf(".5"), g),
                    mul(j, add(one, w, scale(-1, z))),
                ),
            )
            cap = scale(
                -1,
                add(
                    *(
                        dx(mul(h, add(one, scale(mp.mpf(".5"), dot(grad, grad)))), i)
                        for i, h in enumerate(grad)
                    )
                ),
            )
            return (
                add(tr, scale(-1, tp), scale(-1, u)),
                add(j, scale(-1, b)),
                add(pressure, cap, scale(-G, u)),
            )

        for d in [1, 2, 3]:
            jump, flux, _ = boundary()
            for i in range(1, 8):
                if i.bit_count() != d:
                    continue
                ab[0][i] = (-jump[i] - flux[i] / T[i]) / (1 + mu) if T[i] else -jump[i]
                ab[1][i] = ab[0][i] + jump[i]
        jump, flux, stress = boundary()
        assert max(map(abs, jump + flux)) < mp.sqrt(mp.eps)
        return stress

    raw = run()
    for i in [3, 5, 6]:
        assert abs(r[i] - Q) > Q / 8
        if omit and r[i] < Q / 4:
            continue
        u[i] = raw[i] / (G + r[i] ** 2 - M * T[i])
    result = run()
    if not omit:
        assert max(abs(result[i]) for i in [3, 5, 6]) < mp.sqrt(mp.eps)
    return result[7] / 6


def audit(prec):
    mp.dps = prec
    Q = mp.asinh(1)

    def ray(angle, sign):
        return [sign * Q * mp.cos(angle), sign * Q * mp.sin(angle)]

    def triple(t):
        return [ray(0, 1), ray(t, 1), ray(3 * t, -1)]

    x = check(triple(0))
    assert -mp.mpf("1.79158") < 3 * x < -mp.mpf("1.79157")
    print("digits", prec, "three times the symmetric multiplier", mp.nstr(3 * x, 34))
    for exponent in [2, 5, 10, 15]:
        t = mp.mpf(10) ** (-exponent)
        y = check(triple(t))
        print("angle", mp.nstr(t, 3), "absolute error", mp.nstr(abs(y - x), 9))
        assert abs(y - x) < 100 * t * t
    loss = check(triple(0), True)
    assert abs(loss - x) > mp.mpf(".01")
    print(
        "omitting mean feedback changes the multiplier by", mp.nstr(abs(loss - x), 14)
    )
    return x


if __name__ == "__main__":
    a = audit(65)
    b = audit(110)
    assert abs(a - b) < mp.mpf("1e-60")
