"""Independent Cartesian tests using exact rational polynomial arithmetic."""

import sympy as sp
from math import comb

x, y, z = xyz = sp.symbols("x y z")


def pp(a):
    return sp.Poly(a, *xyz, domain=sp.QQ)


def grad(p):
    return tuple(p.diff(v) for v in xyz)


def dot(v, w):
    return sum(a * b for a, b in zip(v, w))


def cross(a, b):
    return tuple(a[i] * b[j] - a[j] * b[i] for i, j in [(1, 2), (2, 0), (0, 1)])


def lap(p):
    return sum(p.diff(i).diff(i) for i in xyz)


def solid(m, ell=0, odd=False):
    # azimuthal harmonic and its solid zonal continuation
    t = sum(
        (-1) ** (j // 2) * comb(ell, j) * x ** (ell - j) * y**j
        for j in range(int(odd), ell + 1, 2)
    )
    p = 0
    a = sp.S.One
    for j in range((m - ell) // 2 + 1):
        k = m - ell - 2 * j
        p += a * t * (x * x + y * y) ** j * z**k
        a = -a * k * (k - 1) / (4 * (j + 1) * (j + 1 + ell))
    p = pp(p)
    assert lap(p).is_zero
    return p


def planar(m):
    return pp(
        sum(
            (-1) ** (j // 2) * comb(m, j) * z ** (m - j) * y**j
            for j in range(0, m + 1, 2)
        )
    )


def field(p):
    a = grad(p)
    b = grad(dot(a, a))
    c = grad(dot(a, b))
    return a, b, c


def variation(data, T):
    a, b, c = data
    A = grad(T)
    B = grad(2 * dot(a, A))
    C = grad(dot(A, b) + dot(a, B))
    return dot(A, cross(b, c)) + dot(a, cross(B, c)) + dot(a, cross(b, C))


def at_axis(p, i, j):
    return sum(c for (a, b, k), c in p.terms() if (a, b) == (i, j))


def tests(N):
    counts = [0, 0, 0]
    for m in range(2, N + 1):
        base = field(solid(m))
        flat = field(planar(m))
        assert dot(base[0], cross(*base[1:])).is_zero
        assert dot(flat[0], cross(*flat[1:])).is_zero
        for k in range(1, m + 1 + (2 if m <= 4 else 0)):
            for ell in range(1, k + 1):
                for odd in [0, 1]:
                    P = solid(k, ell, odd)
                    D = variation(base, P)
                    i, j = (ell, 0) if odd else (ell - 1, 1)
                    coef = at_axis(D, i, j)
                    c = sp.Rational(m * m * (m * m - 1), 4)
                    h = sp.Rational(2 * k + 2 - (m + 1) * ell, 2)
                    g = 2 * m * m * (h * (h - m) + sp.Rational((m * m - 1) * ell, 4))
                    assert coef == 2 * m * c * g * (ell if odd else -ell * ell), (
                        m,
                        k,
                        ell,
                        odd,
                        coef,
                        g,
                    )
                    assert D.is_zero == (ell == 1 and k in (m - 1, m))
                    counts[0] += 1
                    if k == m and ell >= 3:
                        D = variation(flat, P)
                        i, j = (ell - 2, 2) if odd else (ell - 1, 1)
                        coef = at_axis(D, i, j)
                        g = (
                            2
                            * m
                            * m
                            * (ell - 1)
                            * ((ell - 2) if odd else -(2 * m - ell))
                        )
                        assert coef == -2 * m**4 * (m - 1) * g * ell * (
                            (ell - 1) if odd else 1
                        ), (m, ell, odd, coef)
                        counts[1] += 1
        A, B, C = flat
        for d in range(m - 1):
            for odd in range(min(2, d + 1)):
                R = (
                    planar(d)
                    if not odd
                    else pp(
                        sum(
                            (-1) ** (j // 2) * comb(d, j) * z ** (d - j) * y**j
                            for j in range(1, d + 1, 2)
                        )
                    )
                )
                D = variation(flat, R * pp(x))
                lead = at_axis(D, 0, 1 + odd)
                expect = (
                    2
                    * m
                    * m
                    * (d * (d - m) * (d - m + 1) if odd else d * (d + 1) - m * (m - 1))
                )
                # grad P x grad h at z=1 has x-component -2m^4(m-1)y.
                assert lead == -2 * m**4 * (m - 1) * expect and lead != 0, (
                    m,
                    d,
                    odd,
                    lead,
                    expect,
                )
                counts[2] += 1
    print("direct Cartesian checks (zonal; planar homogeneous; planar lower):", counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    tests(8)
