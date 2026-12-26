"""Exact identities used in the proof, with symbolic degrees."""

import sympy as sp

m, k, ell, d = sp.symbols("m k ell d")


def check(label, expr, expected):
    if sp.cancel(expr - expected) != 0:
        raise ArithmeticError((label, sp.factor(expr - expected)))
    print(label, sp.factor(expr))


def mult(a, b, beta, j):
    M = a * (ell - j) + b * j

    def c(t):
        return 2 * t * (2 * t - m)

    H = 4 * M + 2 * m * (k - ell - m + 1)
    J = (m * (2 * m - 2) + m * (m + k - ell - 2) + 2 * M) * H + 2 * (
        c(a) * (ell - j) + c(b) * j
    )
    return J - (m * (4 * m - 6) + 4 * beta) * H


a = -m * (m - 1) / 4
b = 2 * a
z = mult(a, a, a, sp.Symbol("j"))
r = k + 1 - (m + 1) * ell / 2
check("zonal", z, 2 * m**2 * (r * (r - m) + (m * m - 1) * ell / 4))
check(
    "discriminant",
    sp.discriminant(sp.cancel(z / (2 * m**2)), k),
    m * m - (m * m - 1) * ell,
)
check("tilt and shift", z.subs(ell, 1), 2 * m * m * (k - m) * (k - m + 1))
check("zonal Jacobian factor", m * (4 * m - 6) + 4 * a - m * (3 * m - 4), -m)
for j, t in enumerate([-(2 * m - ell), ell - 2]):
    check("planar j=" + str(j), mult(0, b, b, j).subs(k, m), 2 * m * m * (ell - 1) * t)

# At z=1 the first y^q coefficient of S is v, degree d.
# B.grad on a scalar of degree n multiplies that coefficient by m(n-mq).
for q, v in enumerate([1, d]):
    V = 2 * m * (d - m * q) * v
    out = (
        2 * m * m * (m - 1) * d * v
        + m * (m + d - 2 - m * q) * V
        - 2 * m**3 * (m - 1) * v
        - 2 * m * (m - 2) * V
    )
    check(
        "planar lower q=" + str(q),
        out,
        2 * m * m * ([d * (d + 1) - m * (m - 1), d * (d - m) * (d - m + 1)][q]),
    )
