"""Necessary tests on a potential jet. Never certifies extension of a jet."""

from pathlib import Path
from fractions import Fraction
import json
import sys
import sympy as sp
from audit import pp, xyz, x, y, z, field, lap, dot, cross, grad


def read(obj):
    if type(obj) is not dict or set(obj) != {"order", "terms"}:
        raise ValueError("need order and terms")
    n = obj["order"]
    if type(n) is not int or n < 4 or type(obj["terms"]) is not list:
        raise ValueError("integer order >= 4 and term list required")
    p = {}
    for row in obj["terms"]:
        if type(row) is not list or len(row) != 4:
            raise ValueError("need i,j,k,value")
        exp = tuple(row[:3])
        if not all(type(i) is int and i >= 0 for i in exp) or sum(exp) > n or exp in p:
            raise ValueError("exponent out of range or duplicate")
        if type(row[3]) not in (int, str):
            raise ValueError("exact coefficient required")
        p[exp] = sp.Rational(Fraction(row[3]))
    return sp.Poly.from_dict(p, *xyz, domain=sp.QQ), n


def rows(phi, n):
    # For K Phi the unknown term of degree n+1 can affect degree n.
    a = grad(phi)
    cols = a + cross(tuple(map(pp, xyz)), a)
    keys = sorted({k for c in cols for k in c.monoms() if 0 < sum(k) < n})
    return keys, sp.Matrix([[p.coeff_monomial(k) for p in cols] for k in keys])


def inspect(phi, n):
    if not lap(phi).is_zero:
        raise ValueError("not harmonic")
    B, H, J = field(phi)
    if not any(v.nth(0, 0, 0) for v in B):
        raise ValueError("field vanishes at center")
    keys, M = rows(phi, n)
    ids = M.T.rref()[1]
    result = {"rank": len(ids)}
    if len(ids) == 6:
        result["witness"] = [keys[i] for i in ids]
        result["det"] = str(M[list(ids), :].det())
    m = min((sum(t) for t in phi.monoms() if sum(t) > 1), default=2)
    limit = max(n - 4, 4 * m - 11) if m >= 3 else n - 4
    result["order_checked"] = limit

    # At most one more derivative acts on X or D.
    def trim(p):
        return sp.Poly.from_dict(
            {t: c for t, c in p.terms() if sum(t) <= limit + 1}, *xyz, domain=sp.QQ
        )

    X = tuple(map(trim, cross(tuple(map(trim, H)), tuple(map(trim, J)))))
    D = trim(dot(B, X))
    d = grad(D)
    bad = []
    for i, p in enumerate(
        (dot(X, d),)
        + tuple(
            D * (dot(X, grad(b)) - dot(B, grad(v))) + dot(B, d) * v
            for b, v in zip(B, X)
        )
    ):
        defects = [(t, c) for t, c in p.terms() if c and sum(t) <= limit]
        if defects:
            t, c = min(defects, key=lambda tc: (sum(tc[0]), tc[0]))
            bad.append((i, t, str(c)))
    result["first_defects"] = bad
    return result


def tests():
    from audit import solid, planar

    a = solid(4).as_expr().subs({x: x - 2, y: y + 1})
    cases = [
        ("constant field", pp(z), 4, 2),
        ("non-Killing generator", pp(x * y + x), 4, 5),
        ("nonzero C", pp(x * y + z), 4, 5),
        ("shifted axial", pp(a), 5, 5),
        ("planar plus linear", planar(4) + pp(x), 5, 5),
        ("unequal eigenvalues", pp(x * x + 2 * y * y - 3 * z * z + x + y + z), 4, 6),
        ("low order blind spot", pp(x * y + z) + solid(4), 5, 6),
        ("same polynomial to higher order", pp(x * y + z) + solid(4), 10, 6),
        ("delayed obstruction", pp(z) + solid(4, 1) + solid(4, 2), 5, 6),
    ]
    for i, (label, P, n, r) in enumerate(cases):
        result = inspect(P, n)
        print(label, result)
        if result["rank"] != r or bool(result["first_defects"]) != (i in (5, 7, 8)):
            raise ArithmeticError(label)
    invalid = [
        dict(order=4, terms=[[0, 0, 1, True]]),
        dict(order=4, terms=[[0, 0, 1, 1.2]]),
        dict(order=4, terms=[[0, 0, 5, 1]]),
        dict(order=4, terms=[[0, 0, 1, 1]] * 2),
        dict(order=4, terms=[[0, 0, 1, 1], [2, 0, 0, 1]]),
        dict(order=4, terms=[[1, 1, 0, 1]]),
        dict(order=3, terms=[]),
    ]
    for o in invalid:
        try:
            inspect(*read(o))
        except ValueError:
            continue
        raise ArithmeticError(o)
    print("invalid inputs rejected:", len(invalid))


def unique(pairs):
    if len(dict(pairs)) != len(pairs):
        raise ValueError("duplicate key")
    return dict(pairs)


if __name__ == "__main__":
    if len(sys.argv) == 1:
        tests()
    elif len(sys.argv) == 2:
        result = inspect(
            *read(json.loads(Path(sys.argv[1]).read_text(), object_pairs_hook=unique))
        )
        print(json.dumps(result))
        print(
            "REJECT jet"
            if result["first_defects"]
            else "INCONCLUSIVE on exact existence"
        )
        if result["first_defects"]:
            raise SystemExit(1)
    else:
        raise SystemExit("usage: python jet.py [jet.json]")
