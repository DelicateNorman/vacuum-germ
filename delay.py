"""Direct check of the delayed obstruction in Section 4."""

from audit import solid, pp, z, grad, dot, cross
from jet import rows

for m in range(3, 11):
    P = solid(m, 1) + solid(m, 2)
    rank = rows(P + pp(z), m + 1)[1].rank()
    g = grad(2 * P.diff(z))
    X = cross(g, tuple(p.diff(z) for p in g))
    leading = dot(X, grad(X[2]))
    val = leading.nth(1, 0, 4 * m - 12)
    print("m, rank, degree, coefficient:", m, rank, leading.total_degree(), val)
    if rank != 6 or val != (m - 2) * (2 * (m - 1)) ** 3 * 4 * (m - 2):
        raise ArithmeticError(m)
