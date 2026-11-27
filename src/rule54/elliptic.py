"""Verification and evaluation of specialized curves with rational face entries."""

from flint import fmpq, fmpq_poly
import sympy as sp
from .charges import density
from .conservation import pad
from .curve import quadratic_jet, _eval
from .local import clear_quadratic, multiply
from .model import face, embed


def evaluate(data, u, y):
    """Return L and B at a point on a certified quadratic curve."""
    u, y = map(sp.sympify, (u, y))
    if y * y != _eval(data["g"], u):
        raise ValueError("The point is off the specified curve")
    matrices = []
    for name, size in (("L", 64), ("B", 32)):
        block = data[name]
        if u == 0 and y == data["y_at_zero"]:
            matrices.append(quadratic_jet({**data, **block}, size, 0)[0])
            continue
        vals = []
        for p, q, d in block["formulas"]:
            divisor = _eval(d, u)
            if divisor == 0:
                raise ValueError("A local expansion is required at this point")
            vals.append((_eval(p, u) + _eval(q, u) * y) / divisor)
        matrices.append(
            sp.SparseMatrix(
                size, size, {(i, j): vals[k] for i, j, k in block["entries"]}
            )
        )
    return tuple(matrices)


def verify(data):
    """Return exact half-step, regularity, tangent and B(0) checks."""
    curve = fmpq_poly(data["g"])
    params = tuple(map(sp.Rational, data["params"]))
    gate = face(params)
    g = {
        ij: (fmpq_poly([fmpq(int(v.p), int(v.q))]), fmpq_poly())
        for ij, v in gate.todok().items()
    }
    lax, _ = clear_quadratic(data["L"])
    b, _ = clear_quadratic(data["B"])

    def product(x, y):
        return multiply(x, y, curve)

    left = product(pad(b, 5, 2, 0), product(pad(lax, 6, 0, 1), pad(g, 3, 4, 0)))
    right = product(product(pad(g, 3, 0, 4), pad(lax, 6, 1, 0)), pad(b, 5, 0, 2))
    origin, tangent = quadratic_jet({**data, **data["L"]}, 64, 1)
    (b0,) = quadratic_jet({**data, **data["B"]}, 32, 0)
    inverse = sp.SparseMatrix(gate.inv())
    return (
        left == right,
        origin == sp.eye(64),
        tangent == density(params),
        b0 == embed(inverse, 5, 0) * embed(inverse, 5, 2),
    )
