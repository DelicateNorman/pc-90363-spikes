"""Directed ball bounds on the constants in the scaled problem."""

from flint import arb, ctx

ctx.prec = 200
s = arb(2).sqrt()
Q = (s + 1).log()
x = Q / s
a = (2 * x**2 - x + 1) / (x + 1)
M = 4 * x / (x + 1)
G = 2 * x * x * (1 - x) / (1 + x)
gap = 2 * x * x * (9 * x - 1) / (3 * (x + 1))
S = (
    2
    * x**4
    * (243 * x**3 - 1299 * x * x + 1135 * x - 111)
    / (9 * (x - 1) * (x + 1) * (9 * x - 1))
)
J = arb.pi() / a.sqrt()
B = -2 * Q * S
K = arb(6).sqrt() * M * Q * Q / 3
y = 1 / (B * J).sqrt()
C = 2 * (B / J).sqrt() / K
A = 2 * arb.pi() * Q * y
assert min(a, G, gap, J, B, K, y, A, C) > 0
assert arb("1.89010127") < C < arb("1.89010128")
assert arb("1.61425227") < A < arb("1.61425228")
assert arb("-1.79158") < S < arb("-1.79157")
for name, value in [
    ("Q", Q),
    ("a", a),
    ("G", G),
    ("gap", gap),
    ("stripe", S),
    ("J", J),
    ("B", B),
    ("K", K),
    ("y", y),
    ("C", C),
    ("A", A),
]:
    print(name, value.str(24))
for sign in [-1, 1]:
    u = sign * y
    p = sign * C
    residual = u - J * (K * p * u * u - B * u**3)
    dy = 1 - J * (2 * K * p * u - 3 * B * u**2)
    dp = -J * K * u * u
    dyy = -J * (2 * K * p - 6 * B * u)
    assert (
        residual.contains(0)
        and dy.contains(0)
        and abs(residual) + abs(dy) < arb("1e-48")
    )
    assert dp < 0 and -sign * dyy / dp > 0
    for factor in [arb(1) / 3, arb(2) / 3, arb(3)]:
        assert not (u - J * (K * p * u * u - factor * B * u**3)).contains(0)
print("both folds; endpoint deletion and permutation controls detected")
