"""Exact Sutherland identities on the five elliptic curves in the certificates."""

from .exact_jobs import exact_map
from functools import lru_cache, reduce
from math import lcm
from pathlib import Path
from tempfile import TemporaryDirectory
import pickle
import sympy as sp
from flint import fmpq, fmpq_poly, fmpz, fmpz_poly
from .charges import certificate, density
from .local import clear_quadratic
from .model import FIXED
from .r_surface import extrapolate, integer_samples, scalar_polynomial, setup
from .tangent_r import _chart, _linear_system, verify_node


def _quadratic(radicand, scalar):
    """The pair algebra with y^2=radicand, with integer or rational coefficients."""

    class Element:
        __slots__ = ("a", "b")

        def __init__(self, a=0, b=0):
            self.a, self.b = scalar(a), scalar(b)

        @classmethod
        def raw(cls, a, b):
            obj = cls.__new__(cls)
            obj.a, obj.b = a, b
            return obj

        def __bool__(self):
            return bool(self.a or self.b)

        def __neg__(self):
            return Element.raw(-self.a, -self.b)

        def __add__(self, other):
            if isinstance(other, Element):
                return Element.raw(self.a + other.a, self.b + other.b)
            return Element.raw(self.a + other, self.b)

        __radd__ = __add__

        def __sub__(self, other):
            if isinstance(other, Element):
                return Element.raw(self.a - other.a, self.b - other.b)
            return Element.raw(self.a - other, self.b)

        def __rsub__(self, other):
            return Element.raw(other - self.a, -self.b)

        def __mul__(self, other):
            if isinstance(other, Element):
                return Element.raw(
                    self.a * other.a + radicand * self.b * other.b,
                    self.a * other.b + self.b * other.a,
                )
            return Element.raw(self.a * other, self.b * other)

        __rmul__ = __mul__

        def inverse(self):
            norm = self.a * self.a - radicand * self.b * self.b
            return Element.raw(self.a / norm, -self.b / norm)

        def __truediv__(self, other):
            if isinstance(other, Element):
                return self * other.inverse()
            return Element.raw(self.a / other, self.b / other)

        def __pow__(self, exponent):
            if exponent != 2:
                raise ValueError("The proof requires only the quadratic power")
            return self * self

        def __eq__(self, other):
            if isinstance(other, Element):
                return self.a == other.a and self.b == other.b
            return self.a == other and not self.b

    return Element


@lru_cache(maxsize=5)
def _data(name):
    data = certificate(name)
    return data, data.get("L", data), fmpq_poly(data["g"])


@lru_cache(maxsize=5)
def _slope(name):
    data, _, _ = _data(name)
    params = tuple(map(sp.Rational, data.get("params", FIXED)))
    return {k: fmpq(int(v.p), int(v.q)) for k, v in density(params).todok().items()}


@lru_cache(maxsize=5)
def _weights(name):
    _, block, _ = _data(name)
    return [tuple(map(fmpq_poly, v)) for v in block["formulas"]]


def _small_solve(matrix, rhs, cols):
    """Back substitution in a quadratic field on pivot blocks of size at most three."""
    size = len(cols)
    for i in range(size):
        j = next(j for j in range(i, size) if matrix[j][i])
        matrix[i], matrix[j] = matrix[j], matrix[i]
        rhs[i], rhs[j] = rhs[j], rhs[i]
        for j in range(i + 1, size):
            if matrix[j][i]:
                factor = matrix[j][i] / matrix[i][i]
                rhs[j] -= factor * rhs[i]
                for k in range(i + 1, size):
                    matrix[j][k] -= factor * matrix[i][k]
    answer = {}
    for i in reversed(range(size)):
        value = sum(matrix[i][k] * answer[cols[k]] for k in range(i + 1, size))
        answer[cols[i]] = (rhs[i] - value) / matrix[i][i]
    return answer


def _coordinates(name, u):
    _, block, curve = _data(name)
    field = _quadratic(curve(u), fmpq)
    vals = [field(a(u) / c(u), b(u) / c(u)) for a, b, c in _weights(name)]
    local = {(i, j): vals[k] for i, j, k in block["entries"]}
    factor = local[63, 63].inverse()
    local = {k: v * factor for k, v in local.items() if v}
    matrix, source = _linear_system(local, _slope(name))
    chart, _ = _chart()
    solution = {chart["anchor"]: field(0)}
    for cols, ids in chart["blocks"]:
        current = set(cols)
        rows = [matrix[j] for j in ids]
        rhs = [
            source[i]
            - sum(v * solution[j] for j, v in row.items() if v and j not in current)
            for i, row in zip(ids, rows)
        ]
        if len(cols) == 1:
            col = cols[0]
            solution[col] = rhs[0] / rows[0][col]
        else:
            m = [[row.get(k, field(0)) for k in cols] for row in rows]
            solution.update(_small_solve(m, rhs, cols))
    return [solution[k] for k in setup()[3]]


@lru_cache(maxsize=5)
def _integer_local(name):
    _, block, _ = _data(name)
    table, _ = clear_quadratic(block)
    scale = lcm(
        *(int(x.denominator) for a, b in table.values() for p in (a, b) for x in p)
    )

    def to_integer(pol):
        return fmpz_poly([int(x * scale) for x in pol])

    return {k: (to_integer(a), to_integer(b)) for k, (a, b) in table.items()}


def _sample(args):
    name, u, denominator = args
    scale = scalar_polynomial(denominator)(u)
    row = []
    for x in _coordinates(name, u):
        row.extend((scale * x.a, scale * x.b))
    return [(int(x.numerator), int(x.denominator)) for x in row + [scale]]


def _check(args):
    name, u, directory = args
    _, _, curve = _data(name)
    value = curve(u)
    if value.denominator != 1:
        raise ValueError("The certificate uses an integral affine curve model")
    field = _quadratic(value.numerator, fmpz)
    pairs = {ij: (a(u), b(u)) for ij, (a, b) in _integer_local(name).items()}
    g = reduce(fmpz.gcd, (v for ab in pairs.values() for v in ab), fmpz(0))
    local = {ij: field(a // g, b // g) for ij, (a, b) in pairs.items() if a or b}
    h = _slope(name)
    hd = lcm(*(int(v.denominator) for v in h.values()))
    integer_h = {k: v.numerator * (hd // v.denominator) for k, v in h.items()}
    with (Path(directory) / str(u)).open("rb") as stream:
        row = pickle.load(stream)
    coords = [field(row[j], row[j + 1]) for j in range(0, len(row) - 1, 2)]
    return verify_node(local, integer_h, hd, coords, fmpz(row[-1]))


def verify(name, workers=3):
    """Reconstruct both rational coefficient arrays and prove the quadratic identity."""
    data = certificate("elliptic_tangent_r")["fibres"][name]
    base_size = data["coefficient_degree"] + 1
    start = data["first_u"]
    normalized = scalar_polynomial(data["normalized_denominator"])
    if not normalized(start):
        raise ValueError("The homogeneous solution has a zero anchor here")
    degree_l = max(
        max(a.degree(), b.degree() + 2) for a, b in _integer_local(name).values()
    )
    degree = base_size - 1 + 2 + 3 * degree_l
    if degree != data["residual_bound"] or degree_l != data["local_weighted_degree"]:
        raise ValueError("Incorrect independent weighted degree bound")
    with TemporaryDirectory(prefix="rule54-elliptic-tangent-") as directory:
        raw = exact_map(
            _sample,
            (
                (name, u, data["normalized_denominator"])
                for u in range(start, start + base_size)
            ),
            workers,
        )
        _, base = integer_samples([[fmpq(a, b) for a, b in row] for row in raw])
        del raw
        for first in range(0, degree + 1, base_size):
            if first == 0:
                part = base
            else:
                part = extrapolate(
                    base, min(base_size, degree + 1 - first), offset=first - base_size
                )
            for i in range(part.nrows()):
                row = [part[i, j] for j in range(part.ncols())]
                divisor = reduce(fmpz.gcd, row, fmpz(0))
                if not divisor:
                    return False, degree + 1
                with (Path(directory) / str(start + first + i)).open("wb") as stream:
                    pickle.dump([int(v // divisor) for v in row], stream, protocol=5)
        del part, base
        ok = exact_map(
            _check,
            ((name, u, directory) for u in range(start, start + degree + 1)),
            workers,
        )
    return all(ok), degree + 1
