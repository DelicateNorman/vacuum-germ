"""An exact screw-symmetric harmonic field as a regular D != 0 control."""

from math import factorial
from pathlib import Path
import json
from audit import x, y, z, field, grad, dot, cross, pp, lap
from jet import inspect, read


def screw(n):
    p = z
    for j in range((n + 1) // 2):
        for t in range(n - 2 * j):
            factor = 4**j * factorial(j) * factorial(j + 1) * factorial(t)
            p += (
                (x if t % 2 == 0 else y)
                * (-1) ** (t // 2)
                * z**t
                * (x * x + y * y) ** j
                / factor
            )
    return pp(p)


def run(n):
    p = screw(n)
    if not lap(p).is_zero:
        raise ArithmeticError(n)
    data = {"order": n, "terms": [[*k, str(v)] for k, v in p.terms()]}
    if read(data) != (p, n):
        raise ArithmeticError("coefficient round trip")
    B, H, J = field(p)
    X = cross(H, J)
    D = dot(B, X)
    K = tuple(map(pp, (-y, x, 1)))
    # K Phi and X = D K are determined through n-1 and n-3 respectively.
    for r, L in [(dot(K, grad(p)) - 1, n - 1)] + [
        (v - D * w, n - 3) for v, w in zip(X, K)
    ]:
        if any(c and sum(k) <= L for k, c in r.terms()):
            raise ArithmeticError(r)
    check = inspect(p, n)
    print("screw: D at center", D.nth(0, 0, 0), check)
    if D.nth(0, 0, 0) != 1 or check["rank"] != 5 or check["first_defects"]:
        raise ArithmeticError(n)
    Path("screw.json").write_text(json.dumps(data) + "\n")


if __name__ == "__main__":
    run(5)
