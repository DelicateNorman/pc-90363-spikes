"""One displaced circle and three equal ones: endpoint weights by two exact representations."""

from mpmath import mp


def evaluate(L):
    q = mp.asinh(1)
    eta = mp.exp(-L)
    b = eta**2
    c = 4 * q * q
    d = (2 * q + eta) ** 2
    # Squared length has endpoints 0,c and b,d. A complete elliptic integral.
    m = (c - b) * d / (c * (d - b))
    total = 2 * mp.ellipk(m) / (mp.pi**3 * mp.sqrt(c * (d - b)))

    # Independent integrals over the two halves after x=b+(c-b)sin^2(t).
    # Use tan(t)=exp(v); positive and negative v sample the opposite edges.
    def integral(sign):
        def f(u):
            e = mp.exp(2 * sign * u)
            return 2 * mp.sqrt(e / ((b + c * e) * (d - b + (d - c) * e))) / mp.pi**3

        h = L if sign == -1 else L / 2
        return mp.quad(f, [0, h / 2, h, h + 8, h + 32, h + 80, mp.inf])

    left, right = integral(-1), integral(1)
    assert abs(left + right - total) < mp.mpf("1e-34")
    return left, right, total


if __name__ == "__main__":
    mp.dps = 100
    q = mp.asinh(1)
    norm = 4 * mp.pi**3 * q * q
    prev = None
    for L in [10, 20, 40]:
        x = evaluate(L)
        if prev:
            slopes = [norm * (s - t) / (L / 2) for s, t in zip(x, prev)]
            print(L // 2, L, "normalized increments", *[mp.nstr(z, 18) for z in slopes])
        prev = x
    assert max(abs(s - t) for s, t in zip(slopes, [2, 1, 3])) < mp.mpf("1e-7")
